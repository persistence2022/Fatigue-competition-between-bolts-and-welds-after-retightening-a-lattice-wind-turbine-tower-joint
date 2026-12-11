from pathlib import Path
import csv, json, math, hashlib
from collections import Counter, defaultdict
from decimal import Decimal

here=Path(__file__).resolve().parent
source=here
out=here/'tables'/'summaries'
out.mkdir(parents=True,exist_ok=True)
def readcsv(f):
    with f.open(encoding='utf-8-sig') as stream:return list(csv.DictReader(stream))
def writecsv(rows,filename):
    with (out/filename).open('w',newline='',encoding='utf8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
def h(f):return hashlib.sha256(f.read_bytes()).hexdigest()
writing=source/'analysis/writing'
p=writing/'Exposure_windows.csv'
q=writing/'Exposure_windows.json'
data=source/'results/sensor_budget.csv'
raw=readcsv(p)
checks=json.loads(q.read_text('utf8'))
assert len(raw)==len(checks)==12
window=[]
for z,v in zip(raw,checks):
    assert (z['bolt_curve'],z['weld_assessment'],z['future'])==(v['grade'],v['weld'],v['future'])
    assert float(z['prefix_survival_end_blocks'])==v['admissible_until']
    if not v['intervals']:
        assert z['bolt_curve'] in ['F1','EC3'] and int(z['qualifying_integer_count'])==0
        continue
    lo,hi=v['intervals'][0]
    assert len(v['intervals'])==1 and z['bolt_curve']=='W3'
    assert math.floor(lo)+1==math.ceil(hi)-1==44528
    assert abs(hi-lo-float(z['width_prior_blocks']))<1e-10
    left,right=[(t/44528-1)*1e6 for t in (lo,hi)]
    assert max(abs(x-y) for x,y in zip((left,right),v['old_rate_multiplier_ppm_around_44528'][0]))<1e-8
    window.append(dict(weld=z['weld_assessment'],counting=z['future'],start_exclusive=lo,end_exclusive=hi,width_blocks=hi-lo,
                       lower_rate_change_ppm=left,upper_rate_change_ppm=right))
writecsv(window,'Table_S2.csv')
threshold=Decimal("1.100000000001")
groups=defaultdict(list)
seen=set()
for row in readcsv(data):
    key=tuple(row[k] for k in ('old','future','x','radius','centre'))
    assert key not in seen
    seen.add(key)
    groups[key[:2]].append(row)
obs=[]
for (old,future),g in groups.items():
    assert len(g)==8*144*3 and len(set(x['target'] for x in g))==1
    assert set(Counter(x['x'] for x in g).values())=={432}
    ranks=Counter(int(x['minSensors']) for x in g)
    counts=[sum(Decimal(x[k])>threshold for x in g) for k in ['none','targetOnly','bestOne','allKnown']]
    for x in g:
        m=int(x['minSensors'])
        none,target,best,all_known=(Decimal(x[k])>threshold for k in ['none','targetOnly','bestOne','allKnown'])
        assert none<=target<=best<=all_known
        assert none==(m==0) and best==(0<=m<=1) and all_known==(m>=0)
    a,b,c,d=counts
    assert a==ranks[0] and c==ranks[0]+ranks[1] and d==len(g)-ranks[-1]
    obs.append(dict(prior=old,future=future,target=g[0]['target'].zfill(2),reports=len(g),unobserved=a,target_only=b,
                    best_at_most_one=c,all_observed=d,competitor_instead_of_target=c-b,requires_multiple=d-c))
assert len(groups)==6 and len(seen)==20736
sums={k:sum(t[k] for t in obs) for k in list(obs[0])[3:]}
assert sums['unobserved']==1296 and sums['all_observed']==8403 and sums['best_at_most_one']==6200
writecsv(obs,'Table_S3.csv')
proof={'input_sha256':{x.name:h(x) for x in [p,q,data]},'rate_bounds_verified':len(window),'prior_block_count':44528,
       'input_report_keys':len(seen),'duplicate_keys':0,'sums':sums,'tolerance':1e-12,
       'rowwise_conditions':'All four information budgets nested in success. Integer minimum count agrees independently at budgets 0, 1 and 24.'}
print(json.dumps(proof,indent=2))
