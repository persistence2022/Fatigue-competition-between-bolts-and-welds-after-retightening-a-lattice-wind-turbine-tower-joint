from pathlib import Path
from itertools import product
from collections import defaultdict
import json,hashlib,sys
import numpy as np,pandas as pd
out=Path(__file__).resolve().parent
root=out.parents[1]
src=root/'primary_tables'
old=defaultdict(dict);log=[];identical=[]
B=['EC3','F1','W3'];W=['DNV','IIW'];V=['normal','sector']
def acquire(group):
 ref=None
 for k,sub in enumerate(['spatial000_vs_uniform30','spatial180_vs_uniform30','ff_points4_29']):
  p=src/sub/(group+('_four_cell_points.csv.gz' if k==2 else '_matched_points.csv.gz'))
  df=pd.read_csv(p,usecols=[0,1,2,3,4] if k==2 else [0,1,2],float_precision='round_trip')
  key=df.pop('material_key').str.replace(' ','',regex=False)
  assert not key.duplicated().any()
  if k==0:ref=key
  same=bool(key.equals(ref))
  if not same:
   assert set(key)==set(ref);df.index=key;df=df.loc[ref].reset_index(drop=True)
  with p.open('rb') as file:log.append(dict(file=p.relative_to(root).as_posix(),rows=len(key),sha256=hashlib.file_digest(file,'sha256').hexdigest(),same_as_first_normalized_key_order=same))
  assert np.isfinite(df.values).all() and (df.values>=0).all()
  if k==0:old[group]['U']=df.iloc[:,0].values;old[group]['W45']=df.iloc[:,1].values
  elif k==1:
   assert np.array_equal(old[group]['U'],df.iloc[:,0].values)
   old[group]['W225']=df.iloc[:,1].values
  else:
   for name in ('H0','H1','L0','L1'):old[group][name]=df['D_'+name].values
 if group.startswith('main_'):
  labels=[json.loads(z) for z in ref]

  ix=sorted(range(len(labels)),key=lambda ii:tuple(labels[ii]))
  ids=np.array([labels[t][0] for t in ix]).reshape(24,10,144)
  ang=np.array([labels[t][-1] for t in ix]).reshape(24,10,144)
  assert (ids==np.array([f'main_{z:02d}' for z in range(1,25)])[:,None,None]).all()
  assert (ang==np.arange(-180,180,2.5)[None,None,:]).all()
  for beg in range(0,len(labels),144):assert len({tuple(labels[t][:-1]) for t in ix[beg:beg+144]})==1
  for state,row in old[group].items():old[group][state]=row[ix].reshape(24,10,144)
for name in [g+'_'+b for g,b in product(['main','side'],B)]+[f'weld_{w}_{v}_characteristic' for w,v in product(W,V)]:acquire(name)
pd.DataFrame(log).to_csv(out/'sources.csv',index=False,encoding='utf-8-sig')
def horizon(a,b,count,axis=None):

 v=np.full(np.broadcast_shapes(a.shape,b.shape),np.inf)
 np.divide(1-count*a,b,out=v,where=b>0)
 return np.min(v,axis=axis)
def solve(pair,code):
 j,k=pair;P,Q=old['main_'+code][j],old['main_'+code][k]
 sp,sq=old['side_'+code][j],old['side_'+code][k]
 fresh=horizon(np.zeros_like(P),Q,0,(1,2))






 worst={0:P,45:np.lib.stride_tricks.sliding_window_view(np.pad(P,((0,0),(0,0),(18,18)),mode='wrap'),37,axis=2).max(-1),180:P.max(2,keepdims=True)}
 xi={0:np.array([0]),45:np.arange(-18,19),180:np.arange(-72,72)}
 index={r:(np.arange(144)[None,:]-vals[:,None])%144 for r,vals in xi.items()}
 for w,v in product(W,V):
  tw=old[f'weld_{w}_{v}_characteristic'];wp,wq=tw[j],tw[k]
  peak=max(P.max(),sp.max(),wp.max())
  for x in (0,.5,.95,.98,.99,.999):
   scale=x/peak
   bound=min(horizon(sp,sq,scale),horizon(wp,wq,scale))
   retained=horizon(P,Q,scale,(1,2));keep0=min(bound,retained.min());cap0=min(bound,fresh.min())
   assert keep0>0 and keep0<=cap0*(1+1e-12) and np.isfinite(cap0)



   eligible=[]
   for b in range(24):
    changed=retained.copy();changed[b]=fresh[b]
    if min(bound,changed.min())>keep0:eligible.append(b)
   for r in [0,45,180]:
    gain=np.ones(24)
    if eligible:
     possible=horizon(worst[r],Q,scale,(1,2))
     for b in eligible:
      other=min(bound,np.delete(possible,b).min())


      rot=np.take(P[b],index[r],axis=1)
      old_best=horizon(rot,Q[b,:,None,:],scale,(0,2)).max()
      gain[b]=min(other,fresh[b])/min(other,old_best)
    lower=gain.max();ident=int(np.argmax(gain)+1) if lower>1+1e-12 else 0
    yield dict(old=j,future=k,bolt=code,weld=w,view=v,x=x,radius=r,keep0=keep0,cap0=cap0,lower=lower,id=ident)
spatial=['U','W45','W225'];pairs=list(product(spatial,repeat=2))+[('L0','H0'),('L1','H1')]+[(q,q) for q in ['L0','L1','H0','H1']]
rows=[row for pair in pairs for code in B for row in solve(pair,code)]
df=pd.DataFrame(rows)
assert len(df)==3240 and not df.duplicated(subset=list(df.columns[:7])).any()
assert (df.lower>=1).all() and (np.diff(df.lower.values.reshape(-1,3),axis=1)<=1e-11).all()
df.to_csv(out/'direct.csv',index=False,encoding='utf-8-sig')
print('rows',len(df),'keys in original order',sum(z['same_as_first_normalized_key_order'] for z in log))
print(df.groupby('radius').id.apply(lambda s:(s>0).sum()))
print('identities',sorted(df.id.unique()))
