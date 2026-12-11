import csv, hashlib, itertools, json
from pathlib import Path
import numpy as np
import pandas as pd

here=Path(__file__).resolve().parent
study=here.parents[1]
data=study/'competition'/'data'
rows=pd.read_csv(here/'target_opportunity.csv',float_precision='round_trip')
cfg=json.loads((study/'competition/config.json').read_text('utf8'))
cols={name:i for i,name in enumerate(cfg['old'])}
rng=np.random.default_rng(141210)

def action_gains(times,fresh,nonmain):
    baseline=min(nonmain,min(times))
    after=[min(fresh[j],min(np.delete(times,j)),nonmain) for j in range(len(fresh))]
    return np.array(after)/baseline


worst_error=0.
for _ in range(120):
    times=rng.integers(1,13,(4,3)).astype(float)
    fresh=times.max(axis=1)+rng.integers(0,5,4)
    nonmain=rng.integers(1,20)
    scores=np.array([action_gains(np.array(a),fresh,nonmain) for a in itertools.product(*times)])
    explicit=(scores.max(axis=1)[:,None]-scores).max(axis=0)
    U=scores.max(axis=0)
    predicted=[max(0,max(np.delete(U,j))-1) for j in range(4)]
    worst_error=max(worst_error,float(np.max(abs(explicit-predicted))))
assert worst_error<1e-12

def arr(name):
    with (data/(name+'.bin')).open('rb') as handle:
        return np.fromfile(handle,'<f8').reshape(7,-1).T
main=arr('main_W3')
side=arr('side_W3')
weld=arr('weld_DNV_normal')
records=[]
bounds=[]

for old,new,x in [('W225','W225',.95),('W225','U',.99),('L1','L1',.90)]:
    a,b=cols[old],cols[new]
    n=x/max(main[:,a].max(),side[:,a].max(),weld[:,a].max())
    P=main[:,a].reshape(24,10,144)
    U=main[:,b].reshape(24,10,144)
    cap=min(np.min((1-n*side[:,a])/side[:,b]),np.min((1-n*weld[:,a])/weld[:,b]))
    fresh=1/U.max(axis=(1,2))
    for radius in cfg['radii']:
        degrees=np.arange(-180,180,2.5)
        degrees=degrees[abs(degrees)<=radius]
        times=np.array([np.min((1-n*P)/np.roll(U,-round(phi/2.5),axis=2),axis=(1,2)) for phi in degrees]).T
        shortest=times.argmin(axis=1)
        longest=times.argmax(axis=1)
        best=[]
        for target in range(24):
            state=longest.copy()
            state[target]=shortest[target]
            horizons=times[np.arange(24),state]
            gains=action_gains(horizons,fresh,cap)
            best.append(gains[target])
            rec=dict(old=old,future=new,x=x,radius=radius,target=target+1,
                     achievedUpper=gains[target],highestOther=float(np.delete(gains,target).max()),
                     retained=min(horizons.min(),cap),after=gains[target]*min(horizons.min(),cap))
            records.append(dict(**rec,**{f'phi{j+1:02}':v for j,v in enumerate(degrees[state])}))
        best=np.array(best)
        rule=np.argsort(-best,kind='stable')
        selected=rows.query("old==@old and future==@new and x==@x and radius==@radius and bolt=='W3' and weld=='DNV' and view=='normal'").iloc[0]
        for label, observed,expected in [('best',best[rule[0]],selected.upper),('second',best[rule[1]],selected.runnerUpUpper)]:
            assert abs(observed-expected)<1e-9*max(1,observed),(label,observed,expected)
        for j,val in enumerate(best):
            bounds.append(dict(old=old,future=new,x=x,radius=radius,bolt=j+1,upper=val,
                               opportunityLoss=max(0,np.delete(best,j).max()-1)))
pd.DataFrame(bounds).to_csv(here/'action_bounds.csv',index=False)
pd.DataFrame(records).to_csv(here/'angular_witnesses.csv',index=False)
out={'finite_enumerations':120,'joint_states_per_example':81,'max_difference':worst_error,
     'attainment_witnesses':len(records),'source_rows':len(rows),'angular_unit':'degree',
     'global_counts':{str(r):int(sum((rows.radius==r)&(rows.viableTargets>=2))) for r in cfg['radii']}}
(here/'selection_checks.json').write_text(json.dumps(out,indent=2),'utf8')
print(out)
