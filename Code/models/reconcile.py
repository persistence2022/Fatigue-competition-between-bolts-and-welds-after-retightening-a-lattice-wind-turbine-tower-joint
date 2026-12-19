from phase import *
import pandas as pd
def bytarget(h,f,O):
 lo=h.min(axis=1);hi=h.max(axis=1)
 n=len(f)
 rivals=lambda v:np.where(np.eye(n,dtype=bool),np.inf,v[None,:]).min(1).clip(max=O)
 bmin,bmax=rivals(lo),rivals(hi)
 lower=np.minimum(bmin,f)/np.minimum(bmin,hi);upper=np.minimum(bmax,f)/np.minimum(bmax,lo)
 return lower,upper
def scan(base,rates,out,skip=1,last=15,units=500):
 cfg=json.loads((base/'competition/config.json').read_bytes())
 names=cfg['old'];z=3600000//units//skip;u=np.arange(-z//2,z//2)
 counters=[];records=[];witness=[];T=cfg['tau']+cfg['tie']
 for t,(i,j) in enumerate(cfg['pairs'][:last],1):
  a,b=names[i-1],names[j-1]
  start=time.perf_counter()
  for curve in cfg['choices']:
   def dat(label):return [load(s,label,rates,skip,units) for s in (a,b)]
   p,v=dat('main_'+curve);s,sv=dat('side_'+curve)
   pid=int(p.max((1,2)).argmax());residual={}
   for weld in cfg['welds']:
    w,wv=dat('weld_'+weld);limit=max(p.max(),s.max(),w.max())
    age=[('grid',x/limit,x)for x in cfg['x']]
    if a=='W225' and b=='U' and curve=='W3':
     age+=[('absolute',n,n*limit)for n in cfg['exampleN']]
    for kind,n,x in age:
     info=dict(old=a,future=b,bolt=curve,weld=weld.split('_')[0],view=weld.split('_')[1],x=x,n=n,kind=kind)
     if n not in residual:
      h,f=htimes(p,v,n)
      q0=(t*719+len(residual)*1213+int(n))%z
      for q in [z//2,q0]:
       raw=np.roll(v,-int(u[q]),axis=2)
       with np.errstate(divide='ignore',invalid='raise'):brute=np.min((1.-p*n)/raw,axis=(1,2))
       assert np.allclose(h[:,q],brute,rtol=4.e-14,atol=0.)
      residual[n]=(h,f)
     h,f=residual[n]
     side=1/(sv/(1.-n*s)).max()
     toe=1/(wv/(1.-n*w)).max()
     O=min(side,toe)
     keep=min(h[:,z//2].min(),O)
     hi=h.max(1);lo=h.min(1)
     for deg in cfg['radii']:
      e=round(deg*z/360);sl=slice(z//2-e,z//2+e+1);zone=h[:,sl]
      lower,upper=bytarget(zone,f,O)
      ls,us=max(lower),max(upper)
      A=np.argsort(-upper,kind='stable');best=A[0];second=A[1]
      if us<=1+1.e-12:best=h[:,z//2].argmin()
      L=np.minimum(O,np.delete(lo,best).min())
      recorded=min(L,f[best])/min(L,zone[best].max())
      rivals=upper.copy();rivals[pid]=1
      records.append(dict(**info,radius=deg,keep0=keep,side=side,toe=toe,lower=ls,upper=us,status=int(ls>T)-int(us<=T),onlyTarget=recorded,allKnown=lower[best],viableTargets=int((upper>T).sum()),runnerUpUpper=upper[second],priorPeakWorstLoss=rivals.max()-1.))
      if (a,b) in [('W225','U'),('W225','W225'),('L1','L1')] and kind=='grid'and abs(x-.95)<1e-7 and curve=='W3' and weld=='DNV_normal':
       for site in range(24):
        ids=zone.argmax(1);ids[site]=zone[site].argmin()
        values=zone[np.arange(24),ids]
        old=min(O,values.min())
        exclude=np.where(np.eye(24,dtype=bool),np.inf,values[None,:]).min(1)
        actual=np.minimum(np.minimum(exclude,O),f)/old
        assert abs(actual[site]-upper[site])<1.e-10
        assert sum(actual>1.+cfg['tie'])<=1
        witness.append(dict(**info,radius=deg,boltId=site+1,phi=u[sl][ids[site]]*360./z,saturated=actual[site],best=actual.max(),winner=int(actual.argmax())+1 if actual.max()>1.+cfg['tie'] else 0))
    del w,wv
   del residual
  print(t,a,b,len(records),round(time.perf_counter()-start,2),flush=True)
  out.mkdir(exist_ok=True,parents=True)
  table(out/'screen_direct.csv',records);table(out/'choice_witness.csv',witness)if witness else None
 return records
def verify(source,out):
 def rd(p):return pd.read_csv(p,float_precision='round_trip')
 a=rd(source/'decision.csv')
 q=rd(out/'screen_direct.csv')
 assert q.shape[0]==a.shape[0]==20224
 idents=['old','future','bolt','weld','view','kind','radius','status']
 assert np.all(a[idents]==q[idents])
 for k in ['x','n','lower','upper','keep0','side','toe','onlyTarget','allKnown']:
  err=(a[k]-q[k]).abs()/np.maximum(1.,q[k].abs())
  assert err.max()<1.e-10,(k,err.max())
  print(k,err.max(),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='verify':verify(Path(sys.argv[2]),Path(sys.argv[3]))
 else:scan(*[Path(x) for x in sys.argv[1:4]],*[int(x)for x in sys.argv[4:]])
