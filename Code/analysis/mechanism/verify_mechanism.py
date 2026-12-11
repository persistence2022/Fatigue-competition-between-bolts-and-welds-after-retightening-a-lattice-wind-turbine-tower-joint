from pathlib import Path
import gzip, hashlib, json, platform
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
base = here.parents[1]
data = base / "competition/data"
sn = base / "intervention/kk_pair/sn"
read = lambda n: pd.read_csv(here / (n + ".csv"), float_precision="round_trip")
reported = read("critical_limits")
limits = read("population_limits")
exclusions = read("exclusion_cases")
expected = {line[66:]: line[:64] for line in (base/"SHA256.txt").read_text("utf-8-sig").splitlines() if line.strip()}
bounds = json.loads((here/"design.json").read_text("utf8"))
tau = bounds["goal_ratio"]
sources, material = [], {}
def checked(path):
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    rel = path.relative_to(base).as_posix()
    assert digest == expected[rel], rel
    sources.append(dict(source=rel, bytes=path.stat().st_size, sha256=digest))
    return path

for channel in ("main_W3","main_F1","main_EC3","side_W3","side_F1","side_EC3","weld_DNV_normal","weld_DNV_sector"):
    with gzip.open(checked(data/(channel+".keys.gz")), "rt", encoding="utf8") as stream:
        keys = [tuple(json.loads(line)) for line in stream]
    old = np.fromfile(checked(data/(channel+".bin")), dtype="<f8").reshape(7,-1)[2]
    one = np.fromfile(checked(sn/(channel+"_damage_f64.bin")), dtype="<f8").reshape(5,-1)
    replay = np.fromfile(checked(sn/(channel+"_stream_f64.bin")), dtype="<f8").reshape(7,-1)
    assert len(keys) == len(set(keys)) == len(old)
    if channel.startswith("main"):
        found = np.flatnonzero([k[0] == "main_04" for k in keys])
        assert np.array_equal(found,np.arange(4320,5760))
    material[channel] = (keys,old,one,replay)

def load_arrays(bolt,weld,arm,n):
    streams = []
    for ch in ["main_"+bolt, "side_"+bolt, "weld_"+weld]:
        keys,old,one,replay = material[ch]
        pop = np.full(len(keys), "weld" if ch.startswith("weld") else ("side" if ch.startswith("side") else "other_main"),dtype="U12")
        if ch.startswith("main"):pop[[k[0]=="main_04" for k in keys]] = "target"
        price,rate = (one[0],one[0]) if arm=="H" else ((one[3],one[1]) if arm=="R" else (replay[1],replay[2]-replay[1]))
        streams.append([pop,n*old,price,rate])
    return (np.concatenate([v[j] for v in streams]) for j in range(4))

def earliest(prior,prefix,rate,used,mask,b):
    mask = mask & (rate>0)
    if not np.any(mask):return np.inf

    return b + np.min(((1-prefix[mask])-used[mask]*prior[mask])/rate[mask])

def error(x,y):
    if np.isnan(x) and np.isnan(y):return 0.
    if np.isinf(x) and x==y:return 0.
    assert np.isfinite(x) and np.isfinite(y),(x,y)
    return abs(x-y)/max(1.,abs(x),abs(y))

def offset_at_limit(prior,prefix,rate,target,when,b):
    def passes(alpha):
        return np.max((1-alpha)*prior[target]+(prefix[target]+(when-b)*rate[target])) <= 1.
    if passes(0.):return 0.
    assert passes(1.)
    low,high=0.,1.
    for _ in range(58):
        mid=(low+high)/2.
        if passes(mid):high=mid
        else:low=mid
    return high

errs=[]; group_ids=["target","other_main","side","weld"]; witness=[]
for row in reported.itertuples():
    b=row.prefix_probes
    pop,prior,prefix,rate=load_arrays(row.bolt,row.weld,row.arm,row.n)
    target=pop=="target"
    retain=np.ones(len(pop));clear=(~target).astype(float);all_pts=np.ones(len(pop),bool)
    status="prior_exhausted" if prior.max()>=1 else ("prefix_exhausted" if (prior+prefix).max()>=1 else "eligible")
    assert row.status==status
    group_rows=limits[(limits.bolt==row.bolt)&(limits.weld==row.weld)&(limits.arm==row.arm)&(limits.n==row.n)]
    assert len(group_rows)==4
    for rec in group_rows.itertuples():
        subset=(pop==rec.population)
        direct_group=earliest(prior,prefix,rate,retain,subset,b)
        errs.append(error(direct_group,rec.horizon))
        if np.isfinite(direct_group):
            offset=0 if rec.channel.startswith("main") else (34560 if rec.channel.startswith("side") else (34560+103680))
            j=offset+int(rec.row)-1
            assert subset[j] and rate[j]>0
            errs.append(error(direct_group,b+(1-prefix[j]-prior[j])/rate[j]))
    match=(exclusions.bolt==row.bolt)&(exclusions.weld==row.weld)&(exclusions.arm==row.arm)&(exclusions.n==row.n)
    for rec in exclusions[match].itertuples():
        mask=all_pts.copy()
        if rec.excluded_code&1:mask &= (pop!="side")
        if rec.excluded_code&2:mask &= (pop!="weld")
        keep=earliest(prior,prefix,rate,retain,mask,b)
        fresh=earliest(prior,prefix,rate,clear,mask,b)
        g=fresh/keep if status=="eligible" and np.isfinite(keep)else np.nan
        errs.extend([error(keep,rec.retained),error(fresh,rec.cleared),error(g,rec.gain)])
    if status!="eligible":continue
    for col in ["alpha_goal","alpha_cap"]:
        value=getattr(row,col)
        if np.isfinite(value):
            when=tau*row.keep_system if col=="alpha_goal" else row.non_target_cap
            found=offset_at_limit(prior,prefix,rate,target,when,b)
            errs.append(error(found,value))
    if not row.dual_removal_can_qualify:continue
    when = tau*row.target_keep
    for ch,critical,other_critical in [("side",row.side_rate_fraction,row.weld_rate_fraction),("weld",row.weld_rate_fraction,row.side_rate_fraction)]:
        for sign in (-1,1):

            mult = np.ones(len(rate))
            mult[pop==ch] = critical*(1+sign*1e-5)
            other="weld" if ch=="side" else "side"
            mult[pop==other] = .5*other_critical
            u=rate*mult
            survivals = prefix+(when-b)*u+clear*prior
            passes = survivals.max()<1
            assert passes==(sign<0),(row, ch,sign,survivals.max())
            h0=earliest(prior,prefix,u,retain,all_pts,b);h1=earliest(prior,prefix,u,clear,all_pts,b)
            assert (h1/h0>tau)==passes
            witness.append(dict(bolt=row.bolt,weld=row.weld,arm=row.arm,n=row.n,group=ch,relative_offset=sign*1e-5,
                                maximum_utilization=survivals.max(),gain=h1/h0,passes=int(passes)))

def identity(r):
    return json.dumps(material[r.channel][0][int(r.row)-1],separators=(",",":"))
limits["material_key"]=[identity(r) for r in limits.itertuples()]
limits["finite"]=np.isfinite(limits.horizon);limits.loc[~limits.finite,"material_key"]=""
limits.to_csv(here/"point_witnesses.csv",index=False,float_format="%.17g")
pd.DataFrame(witness).to_csv(here/"threshold_tests.csv",index=False,float_format="%.17g")
assert max(errs)<1e-9,max(errs)

prior= pd.read_csv(checked(sn/"fig12_gain.csv"),float_precision="round_trip")

rows=reported[reported.arm=="R"].copy()
rows["definition"]=rows.weld.str.replace("DNV_","",regex=False)
common=rows.merge(prior,left_on=["bolt","definition","n"],right_on=["resistance","weld","old_blocks"],validate="one_to_one")
assert len(common)==len(rows)
good=common.status_x=="eligible"
assert max(error(a,b)for a,b in zip(common.gain[good],common.factor_gain[good]))<1e-10
states={"cases":len(reported),"configurations_compared_with_matched_gain_table":len(common),"pointwise_comparisons":len(errs),"maximum_error":max(errs),
        "threshold_side_tests":len(witness),"source_files":len(sources),"python":platform.python_version(),"numpy":np.__version__,"pandas":pd.__version__}
pd.DataFrame(sources).to_csv(here/"source_fingerprints.csv",index=False)
(here/"verification.json").write_text(json.dumps(states,indent=2),encoding="utf8")
print(states)
