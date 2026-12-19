import json,sys,time,hashlib,platform
from pathlib import Path
import numpy as np
import pandas as pd
if not __debug__: raise RuntimeError("Assertions required")
root=Path(__file__).resolve().parent
protocol=json.loads((root/'protocol.json').read_text(encoding='utf8'))
start=time.perf_counter()
g=pd.read_csv(root/'patch_geometry.csv')
b=pd.read_csv(root/'bolt_inputs.csv').set_index('bolt_id')
y=np.load(root/'pressure_inputs.npz')
w=g.tributary_area_mm2.to_numpy()
zero=np.where(y["Henvq"]==0.)[0][0]
P0=y['HenvP'][zero]
d=(y["Hshear5"]-y["Hshear-5"])/10.
slope=np.linalg.norm(d,axis=1)
initial=np.sum(y['Hshear0']*d,axis=1)/np.maximum(1e-14,slope)
extra=np.zeros_like(P0)
sector_records=[]
for key,r in b[b.weak_sector].iterrows():
    mask=(g.nearest_main==key).to_numpy()
    delta=r.U_axial_N-r.H_axial_N
    force=w[mask]@P0[mask]
    assert force>0 and delta>0
    extra[mask]=P0[mask]*delta/force
    sector_records.append(dict(bolt=key,patches=int(mask.sum()),added_normal_N=delta,pre_normal_N=force,applied_N=w[mask]@extra[mask]))
assert abs(w@extra-sum(r['added_normal_N'] for r in sector_records))<1e-7
def save(filename,rows):
    pd.DataFrame(rows).to_csv(root/filename,index=False,encoding="utf-8-sig",float_format="%.17g")
save('normal_transfer.csv',sector_records)

def interp(q,X,P):
    k=np.clip(np.searchsorted(X,q),1,len(X)-1)
    a=(q-X[k-1])/(X[k]-X[k-1])
    return (1.-a)*P[k-1]+a*P[k]
def grid(kind,skip):
    q=y[kind+'envq']
    j=np.unique(np.r_[np.arange(0,len(q),skip),len(q)-1,np.where(q==0)[0]])
    return q[j],y[kind+'envP'][j]

def rms(v,weights):
    return np.sqrt(np.sum(weights*v*v)/np.sum(weights))

def solver(mu=.3,gain=1.,n=1,skip=1,every=1,control=False,record=False,shift=0.):
    sl=slice(None,None,every)
    W=w[sl]
    S=slope[sl]*gain
    ex=extra[sl]
    qh,ph=grid('H',skip)
    qu,pu=grid('U',skip)
    ph=ph[:,sl];pu=pu[:,sl]
    bounds=0.
    def pressure(q,arm):
        nonlocal bounds
        p=interp(q,qu,pu) if arm=='I' else interp(q,qh,ph)
        if arm in ('Rplus','ResetR'):p=p+ex*(1.+shift)
        return mu*p
    def path(vertices,arm):
        nonlocal bounds
        knots=qu if arm=='I' else qh
        for k,(q0,q1) in enumerate(zip(vertices,vertices[1:])):
            internal=knots[(knots>min(q0,q1)) & (knots<max(q0,q1))]
            leg=np.r_[q0,internal if q1>q0 else internal[::-1],q1]
            left=pressure(q0,arm)
            for l,r in zip(leg,leg[1:]):
                right=pressure(r,arm)
                for z in range(1,n+1):
                    frac=z/n
                    limit=left+(right-left)*frac
                    assert np.min(limit)>=-1e-12
                    yield k+1,l+frac*(r-l),S*((r-l)/n),np.maximum(limit,0),z==n
                left=right
    def evolve(t,jump,cap):
        nonlocal bounds
        result=np.clip(t+jump,-cap,cap)
        bounds=max(bounds,np.max(np.abs(result)-cap))
        return result
    cap=pressure(0.,'H')
    t0=np.clip(initial[sl],-cap,cap)
    A=[]
    for history in protocol['histories']:
        t=t0.copy()
        seq=protocol['histories'][0] if control else history
        for _,_,jump,limit,_ in path(seq,'H'):
            t=evolve(t,jump,limit)
        A.append(t.copy())
    A=np.array(A)
    rows=[];segments=[];snapshots={};clusters=[]
    for arm in ['H','Rplus','I','ResetR']:
        cap=pressure(0.,arm)
        post=np.zeros_like(A) if arm=='ResetR' else np.clip(A,-cap,cap)
        for vertices in protocol['probes']:
            amp=vertices[1]
            t=post.copy()
            for cycle in range(1,protocol['cycles']+1):
                base=t.copy()
                m=t.copy();M=t.copy()
                best=0.;amax=rms(t[0]-t[1],W)
                local=np.zeros(len(W))
                peakq=0.;peakleg=0
                for leg,q,jump,limit,knot in path(vertices,arm):
                    t=evolve(t,jump,limit)
                    m=np.minimum(m,t);M=np.maximum(M,t)
                    delta=(t[0]-base[0])-(t[1]-base[1])
                    val=rms(delta,W)
                    absol=rms(t[0]-t[1],W)
                    if val>best: best=val;peakq=q;peakleg=leg
                    amax=max(amax,absol)
                    local=np.maximum(local,np.abs(delta))
                    if knot and record:
                        segments.append(dict(arm=arm,amplitude=amp,cycle=cycle,leg=leg,q=q,increment_rms_MPa=val,absolute_rms_MPa=absol))
                    if knot and n in [1,2,4,8] and skip==1 and every==1 and abs(gain-1)<1e-10 and abs(mu-.3)<1e-10 and not control and shift==0:
                        snapshots[(arm,amp,cycle,leg,round(q,10))]=t.copy()
                ranges=M-m
                rows.append(dict(arm=arm,amplitude=amp,cycle=cycle,mu=mu,gain=gain,subdivision=n,knot_stride=skip,
                          shift=shift,peak_increment_rms_MPa=best,peak_absolute_rms_MPa=amax,
                          range_contrast_rms_MPa=rms(ranges[0]-ranges[1],W),
                          start_gap_rms_MPa=rms(base[0]-base[1],W),end_gap_rms_MPa=rms(t[0]-t[1],W),
                          peak_leg=peakleg,peak_q=peakq,persistent_area_fraction=W[local>1e-8].sum()/W.sum(),
                          range_AB_rms_MPa=rms(ranges[0],W),range_BA_rms_MPa=rms(ranges[1],W),
                          numeric_cycle_change_AB_MPa=rms(t[0]-base[0],W),numeric_cycle_change_BA_MPa=rms(t[1]-base[1],W)))
                if record and cycle==1:
                    for name in b.index[b.index.str.startswith('main')]:
                        take=(g.nearest_main==name).to_numpy()
                        clusters.append(dict(arm=arm,amplitude=amp,nearest_main=name,area_mm2=W[take].sum(),
                        max_site_increment_MPa=local[take].max(),range_difference_rms_MPa=rms((ranges[0]-ranges[1])[take],W[take]),
                        range_AB_rms_MPa=rms(ranges[0,take],W[take]),range_BA_rms_MPa=rms(ranges[1,take],W[take])))
    assert bounds<1e-9
    assert max(r['peak_increment_rms_MPa'] for r in rows if r['arm']=='ResetR')<1e-10
    return rows,segments,snapshots,bounds,clusters


assert np.allclose(np.clip(np.array([-3.,.2,3.]),-1.,1.),[-1.,.2,1.])
test=pd.read_csv(root/'benchmark_reference.csv').merge(pd.read_csv(root/'benchmark_abaqus.csv'),on=['step','element'],validate='one_to_one')
assert len(test)==32
test['abs_error_MPa']=abs(test.reference_MPa-test.solver_MPa)
assert test.abs_error_MPa.max()<1.e-4
save("benchmark_comparison.csv",test)
smoke=solver(every=80)
assert len(smoke[0])==24 and len(w[::80])==67
print('PASS module and 67-site smoke test',flush=True)
core,traces,snapshots,violation,clusters=solver(record=True)
save('probe_summary.csv',core);save('probe_trace.csv',traces);save('probe_sector.csv',clusters)
print('PASS main solve',flush=True)
ctrl=solver(control=True)[0]
null=max(row['peak_increment_rms_MPa'] for row in ctrl)
assert null<1e-10
conv=[]
for n in [2,4,8]:
    sub,_,states,_,_=solver(n=n)
    assert set(snapshots)==set(states)
    err=max(abs(snapshots[k]-states[k]).max() for k in snapshots)
    assert err<1.e-9
    for a,r in zip(core,sub):
        conv.append({**r,'max_common_knot_error_all_MPa':err,'primary_change_MPa':r['peak_increment_rms_MPa']-a['peak_increment_rms_MPa']})
    del states
save('convergence.csv',conv)
scenarios=[]
for mu,gain,skip,shift in [(.3,.5,1,0.),(.3,2.,1,0.),(.3,0.,1,0.),(.2,1.,1,0.),(.4,1.,1,0.),(.3,1.,2,0.),(.3,1.,4,0.),(.3,1.,1,-.01),(.3,1.,1,.01)]:
    scenarios+=solver(mu=mu,gain=gain,skip=skip,shift=shift)[0]
save('sensitivity.csv',scenarios)
check=[]
for arm in ['H','U']:
    q,p=grid(arm,1)
    for v,obs in zip(y[arm+'checkq'],y[arm+'checkP']):
        hat=interp(v,q,p)
        check.append(dict(layout=arm,q=v,archive_rms_MPa=rms(obs,w),envelope_rms_error_MPa=rms(hat-obs,w),max_abs_error_MPa=np.max(abs(hat-obs)),resultant_error_N=w@(hat-obs),area_class_mismatch=w[(hat>.001)!=(obs>.001)].sum()/w.sum()))
save('pressure_return_check.csv',check)

qa=dict(python=sys.version.split()[0],platform=platform.system(),numpy=np.__version__,pandas=pd.__version__,
        protocol_sha256=hashlib.sha256((root/'protocol.json').read_bytes()).hexdigest(),elapsed_s=time.perf_counter()-start,
        patches=len(w),smoke_patches=len(w[::80]),full_area_mm2=w.sum(),weak_sector_added_N=w@extra,
        input_clipped_nodes=int((abs(initial)>.3*P0+1e-10).sum()),max_input_clip_MPa=abs(initial-np.clip(initial,-.3*P0,.3*P0)).max(),
        commercial_benchmark_max_error_MPa=test.abs_error_MPa.max(),same_history_max_MPa=null,
        cap_violation_MPa=violation,max_common_knot_error_MPa=max(a['max_common_knot_error_all_MPa'] for a in conv),
        max_subdivided_peak_change_MPa=max(abs(a['primary_change_MPa']) for a in conv),n_protocol_cases=len(core),n_sensitivity_cases=len(scenarios),
        max_normal_force_quadrature_error_N=pd.read_csv(root/'quadrature.csv').error_N.abs().max())
(root/'verification.json').write_text(json.dumps(qa,indent=2),encoding='utf8')
print('PASS sensitivity and convergence',qa)
