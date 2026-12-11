from pathlib import Path
import argparse,json,hashlib,sys,platform,pandas as pd,numpy as np
d=Path(__file__).resolve().parent;o=d.parent;r=o/'results';k=o/'loading/crosscheck'
def read(f):return pd.read_csv(f,float_precision='round_trip')
a=read(r/'decision.csv');b=read(k/'direct.csv');names=['old','future','bolt','weld','view','x','radius']
t=a[a.kind=='grid'];m=t.merge(b,on=names,suffixes=('','_alt'),validate='1:1');assert len(m)==3240
err=max(abs(m[c]/m[c+'_alt']-1).max() for c in ['keep0','cap0','lower']);assert err<1e-9 and all(m.id==m.id_alt)

g=read(d/'data/reference_exposure.csv');g=g[(g.angle==225)&(g.bolt=='W3')&g.n.isin([43500,44000])]
j=a[a.kind=='absolute'].copy();j.n=j.n.round().astype(int)
j=j.merge(g,on=['n','radius','bolt','weld','view'],validate='1:1',suffixes=('','_s1'))
assert len(j)==64 and (j.id==j.guaranteed_id).all()
e1=max(abs(j.lower-j.minimax_ratio).max(),abs(j.upper-j.possible_ratio).max())
assert e1<1e-9
assert len(t)==20160 and len(a)==20224 and not t.duplicated(names).any()


z=read(r/'robust_onset.csv');z['max_exposure_halfwidth']=(1-z.guaranteed)/2
z['max_old_blocks_halfwidth']=z.windowBlocks/2
z.to_csv(r/'exposure_precision.csv',index=False)
s=read(r/'sensor_budget.csv');assert len(s)==20736
q=s[s.minSensors>=0];assert all((s.minSensors>=0)==(s.allKnown>1.1+1e-12))
F=t.groupby(['old','future','radius']).agg(comparisons=('lower','count'),guaranteed=('status',lambda x:(x==1).sum()),undetermined=('status',lambda x:(x==0).sum()),excluded=('status',lambda x:(x==-1).sum()),coupled=('coupled',lambda x:(x>1.10+1e-12).sum()),aligned=('g0',lambda x:(x>1.10+1e-12).sum()),max_gain=('lower','max')).reset_index()
F.to_csv(r/'case_counts.csv',index=False)

assert (t.allKnown>=t.onlyTarget-1e-10).all() and (t.onlyTarget>=t.noneKnown-1e-10).all()
assert (t.coupled>=t.lower-1e-10).all()
report=dict(rows=len(a),grid=len(t),base_pairs=15,action_count_grid=len(t)*24,baseline_checks=len(j),baseline_max_abs=e1,direct_checks=len(m),direct_max_relative=err,independent_onsets=2880,information_reports=len(s),certifiable=len(q),single_sufficient=int((q.minSensors<=1).sum()),max_sensors=int(q.minSensors.max()),integer_check='not field data',numpy=np.__version__,pandas=pd.__version__,python=platform.python_version())
report['single_sufficient']=int(report['single_sufficient'])
parser=argparse.ArgumentParser();parser.add_argument('--audit-dir',type=Path,default=o/'verification')
audit=parser.parse_args().audit_dir;audit.mkdir(parents=True,exist_ok=True)
(audit/'decision_verification.json').write_text(json.dumps(report,indent=2),'utf8');print(report)
