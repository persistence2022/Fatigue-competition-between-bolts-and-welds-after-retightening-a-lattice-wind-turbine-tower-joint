from pathlib import Path
from collections import Counter
import csv,hashlib,json,itertools
import numpy as np,pandas as pd
out=Path(__file__).resolve().parent
stage=out.parents[1];root=out.parents[1];cache=root/'primary_tables'
age=[.75,.9,.95,.97,.98,.99,.995,.999];radii=[0.,15.,45.];angles=np.arange(-180.,180.,2.5)
pairs=[('W225','U'),('W225','W225'),('L0','H0'),('L1','H1'),('L0','L0'),('L1','L1')]
fields={};files={}
tau=1.1
def get(group):
 values={};key0=None
 for path,schema in [(cache/'spatial180_vs_uniform30'/(group+'_matched_points.csv.gz'),{'U':'D_before','W225':'D_after'}),(cache/'ff_points4_29'/(group+'_four_cell_points.csv.gz'),{t:'D_'+t for t in ['L0','L1','H0','H1']})]:
  with path.open('rb') as f:files[path.relative_to(root).as_posix()]=hashlib.file_digest(f,'sha256').hexdigest()
  tt=pd.read_csv(path,usecols=['material_key',*schema.values()],float_precision='round_trip')
  keys=tt.material_key.str.replace(' ','',regex=False)
  assert keys.is_unique
  if key0 is None:key0=keys
  else:assert keys.equals(key0)
  for state,col in schema.items():
   val=tt[col].to_numpy();assert np.isfinite(val).all() and np.all(val>=0)
   values[state]=val
 if group=='main_W3':
  labels=[json.loads(x) for x in key0];ids=sorted(range(len(labels)),key=lambda i:tuple(labels[i]))
  assert len(ids)==34560 and all(labels[ids[k]][0]=='main_%02d'%(k//1440+1) and labels[ids[k]][-1]==angles[k%144] for k in range(len(ids)))
  assert all(len({tuple(labels[j][:-1]) for j in ids[i:i+144]})==1 for i in range(0,34560,144))
  for c,v in values.items():values[c]=v[ids].reshape(24,10,144)
 return values
M=get('main_W3');side=get('side_W3');weld=get('weld_DNV_normal_characteristic')
def htime(P,Q,n,axis=None):
 return np.min(np.divide(1-n*P,Q,out=np.full(np.broadcast_shapes(np.shape(P),np.shape(Q)),np.inf),where=Q>0),axis=axis)
def listid(seq):return ','.join(f'{i+1:02d}' for i in sorted(seq))
results=[];witnesses=[];branches=[];sampling=set();casechecks=[];oneid_candidates=[];point_details=[];precision=[]
for old,future in pairs:
 p,q=M[old],M[future];F=htime(np.zeros_like(q),q,0,(1,2))
 for x in age:
  n=x/max(p.max(),side[old].max(),weld[old].max())
  O=min(htime(side[old],side[future],n),htime(weld[old],weld[future],n));assert np.isfinite(O) and min(F)>0
  H=np.stack([htime(p,np.roll(q,-int(a/2.5),axis=2),n,(1,2)) for a in angles],axis=1)
  allmin,allmax=H.min(1),H.max(1)
  def gain(j,others,own):
   c=min(O,np.min(others[np.arange(24)!=j]))
   return min(F[j],c)/min(c,own)
  possible=np.array([gain(i,allmax,allmin[i]) for i in range(24)])
  j=int(possible.argmax() if possible.max()>1+1e-12 else p.max((1,2)).argmax())
  other=np.arange(24)!=j
  for rad in radii:
   for center in angles:
    local=np.where(abs((angles-center+180)%360-180)<=rad)[0]
    lo=H[:,local].min(1);hi=H[:,local].max(1)
    def bound(chosen):
     bounds=np.where(chosen,lo,allmin);target=hi[j] if chosen[j] else allmax[j]
     return gain(j,bounds,target)
    def greedy(flag):


     chosen=np.zeros(24,dtype=bool);chosen[j]=flag
     own=hi[j] if flag else allmax[j]
     required=np.flatnonzero(other & (allmin<=tau*own))
     possible=F[j]>tau*own and O>tau*own and np.all(lo[required]>tau*own)
     while True:
      val=bound(chosen)
      if val>tau:
       assert possible and np.array_equal(np.flatnonzero(chosen & other),required)
       return chosen,val,required,own,True
      crit=np.where(chosen,lo,allmin);crit[j]=np.inf
      b=int(crit.argmin())
      if min(F[j],O)<=tau*own or chosen[b] or crit[b]>tau*own:
       assert not possible
       return chosen,val,required,own,False
      chosen[b]=True
    branches_here=[greedy(False),greedy(True)]
    costs=[int(t[0].sum()) if t[4] else 25 for t in branches_here]
    minnum=min(costs) if min(costs)<25 else -1
    subset=np.zeros(24,dtype=bool);none=bound(subset)
    vals=[none]
    for b in range(24):
     subset[b]=True;vals.append(bound(subset));subset[b]=False
    allgain=bound(np.ones(24,dtype=bool));best=max(vals);singleids=np.flatnonzero(np.isclose(vals,best,rtol=5e-13,atol=1e-15)).tolist()
    oneid_candidates.append(singleids)
    results.append(dict(old=old,future=future,x=x,radius=rad,centre=center,target=j+1,none=none,targetOnly=vals[j+1],bestOne=best,oneId=np.argmax(vals),allKnown=allgain,minSensors=minnum,unobserved_target_budget=costs[0] if costs[0]<25 else -1,observed_target_budget=costs[1] if costs[1]<25 else -1))

    key=(old,future,x,rad,center)
    save=(minnum==7 or key in [('W225','U',.75,0.,-180.),('W225','U',.99,0.,0.),('W225','W225',.999,45.,175.),('L1','L1',.9,0.,0.),('L0','L0',.9,15.,150.),('L1','L1',.9,45.,150.)] or minnum not in sampling)
    if not save:continue
    sampling.add(minnum)
    basics=dict(old=old,future=future,x=x,radius=rad,centre=center,target=j+1,minSensors=minnum)
    if minnum==7:
     locked=np.flatnonzero(branches_here[1][0])
     for extra_rad in np.arange(0,47.5,2.5):
      extra=np.where(abs((angles-center+180)%360-180)<=extra_rad)[0]
      lbr=H[:,extra].min(1);ubr=H[j,extra].max()
      restricted=allmin.copy();restricted[locked]=lbr[locked]
      precision.append(dict(centre=center,radius=extra_rad,whole= gain(j,lbr,ubr),seven=gain(j,restricted,ubr),unmeasured_target=gain(j,lbr,allmax[j])))
    def proof_witness(chosen,condition,flag,removed=0):


     phases=[]
     for bolt in range(24):
      opt=local if chosen[bolt] else np.arange(144)
      col=np.argmax(H[bolt,opt]) if bolt==j else np.argmin(H[bolt,opt])
      phases.append(int(opt[col]))
     qx=np.stack([np.roll(q[b],-int(angles[phases[b]]/2.5),axis=1) for b in range(24)])
     times=htime(p,qx,n,(1,2));pre=min(O,times.min())
     times[j]=F[j];post=min(O,times.min());actual=post/pre;expected=bound(chosen)
     assert abs(actual/expected-1)<1e-12 and all(phase in local for b,phase in enumerate(phases) if chosen[b])
     witnesses.append(dict(**basics,target_measured_branch=flag,evaluation=condition,removed=removed,observed=listid(np.flatnonzero(chosen)),phase_vector_deg_by_bolt_01_to_24=json.dumps(angles[phases].tolist()),before_blocks=pre,after_blocks=post,actual_gain=actual,strict_pass=actual>tau))
     return actual
    for flag,(tried,gv,required,own,feas) in enumerate(branches_here):
     chosen=np.zeros(24,dtype=bool);chosen[j]=bool(flag);chosen[required]=True
     weak=required[lo[required]<=tau*own]
     if minnum==7:
      for b in range(24):
       point_details.append(dict(**basics,target_measured_branch=flag,bolt_id=b+1,is_target=(b==j),necessary_competitor=(b in required),demand=tau*own,min_unknown=allmin[b],min_reported=lo[b],max_unknown=allmax[b],max_reported=hi[b],margin_unknown=allmin[b]-tau*own,margin_reported=lo[b]-tau*own,unknown_min_phase_deg=angles[H[b].argmin()],report_min_phase_deg=angles[local[H[b,local].argmin()]]))
     branches.append(dict(**basics,target_measured_branch=flag,maximum_target_lifetime=own,demand=tau*own,fresh_target=F[j],side_weld_limit=O,necessary_competitors=listid(required),insufficient_even_observed=listid(weak),required_sensors_if_feasible=int(chosen.sum()),feasible=feas,gain_with_required=bound(chosen),selected_witness='both possible target membership branches'))
     actual=proof_witness(chosen,'all_necessary',flag)
     assert (actual>tau)==feas
     if minnum==7:

      for b in np.flatnonzero(chosen):
       miss=chosen.copy();miss[b]=False
       failure=proof_witness(miss,'remove_one',flag,b+1)
       if feas:assert failure<=tau
      if not feas:
       bestset=other.copy() if not flag else np.ones(24,dtype=bool)
       assert proof_witness(bestset,'all_allowed_observed',flag)<=tau
     if minnum==7 and feas:

      base_ids=np.flatnonzero(chosen);hist=Counter()
      for mask in itertools.product([False,True],repeat=len(base_ids)):
       tmp=np.zeros(24,dtype=bool);tmp[base_ids]=mask
       if bound(tmp)>tau:hist[int(tmp.sum())]+=1
      casechecks.append(dict(**basics,subsets_examined=2**len(base_ids),strict_pass_counts_by_size=json.dumps(dict(hist)),smallest_size=min(hist)))
d=pd.DataFrame(results);actual=pd.read_csv(stage/'results/sensor_budget.csv',float_precision='round_trip')
keys=['old','future','x','radius','centre']
assert d[keys].equals(actual[keys].astype({k:d[k].dtype for k in keys})), 'Report set or order differs'
assert (d.target==actual.target).all() and (d.minSensors==actual.minSensors).all()
err={k:float(np.max(abs(d[k]/actual[k]-1))) for k in ['none','targetOnly','bestOne','allKnown']}
assert max(err.values())<1e-12
oneid_diff=np.flatnonzero(d.oneId!=actual.oneId)
assert all(od in ids for od,ids in zip(actual.oneId,oneid_candidates))
geometry_source=root/'loading/main_bolt_geometry.csv'
geometry=pd.read_csv(geometry_source,float_precision='round_trip')
geometry['id']=geometry.bolt_id.str[-2:].astype(int)
seven_branches=[b for b in branches if b['minSensors']==7 and b['feasible']]
assert len(seven_branches)==2
required_ids={int(i) for i in seven_branches[0]['necessary_competitors'].split(',')}
assert all({int(i) for i in b['necessary_competitors'].split(',')}==required_ids and b['target']==3 for b in seven_branches)
assert set(geometry.id)==set(range(1,25))
geometry['role']=['target' if i==3 else 'competitor' if i in required_ids else 'other' for i in geometry.id]
geometry.to_csv(out.parent/'Fig13_bolt_locations.csv',index=False,encoding='utf-8-sig')
for nm,data in [('sensor_direct',d),('sensor_witness',witnesses),('sensor_necessary',branches),('sensor_exhaustive_examples',casechecks),('sensor_counterexample_points',point_details),('sensor_report_precision',precision)]:
 pd.DataFrame(data).to_csv(out/(nm+'.csv'),index=False,encoding='utf-8-sig')
receipt=dict(n_reports=len(d),n_cases=int(d[['old','future','x']].drop_duplicates().shape[0]),minSensors_difference=int(sum(d.minSensors!=actual.minSensors)),target_difference=int(sum(d.target!=actual.target)),ratio_comparison_max_relative=err,oneId_argmax_exact_difference=len(oneid_diff),all_reported_oneIds_attain_best_within_rtol=5e-13,count_by_minSensors=d.minSensors.value_counts().sort_index().to_dict(),n_witness=len(witnesses),n_seven=int(sum(d.minSensors==7)),tau=tau,orientations=angles.tolist(),source_sha256=files,sensor_budget_sha256=hashlib.sha256((stage/'results/sensor_budget.csv').read_bytes()).hexdigest())
receipt['geometry_source_sha256']=hashlib.sha256(geometry_source.read_bytes()).hexdigest()
(out/'sensor_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),'utf-8')
print({k:v for k,v in receipt.items() if k not in ['orientations','source_sha256']})
print(pd.DataFrame(branches).query("minSensors==7")[['centre','target_measured_branch','maximum_target_lifetime','demand','fresh_target','side_weld_limit','necessary_competitors','insufficient_even_observed','feasible','gain_with_required']].to_string(index=False))
