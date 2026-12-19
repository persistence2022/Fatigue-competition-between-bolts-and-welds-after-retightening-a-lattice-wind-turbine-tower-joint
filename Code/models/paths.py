from pathlib import Path
import numpy as np
import sys,math,itertools,json
from response import index,rows,balance
from recover import table,cycles,stress
from probe_fields import orient
from decimal import Decimal,localcontext
from fractions import Fraction
def capacity_delta(a,b):
 with localcontext()as ctx:
  ctx.prec=65
  x,y,p,q=[Decimal.from_float(float(k))for k in (a['initial'],b['initial'],a['priorRate'],b['priorRate'])]
  if p==q:diff=(y-x)/p
  else:diff=((q-p)+(y*p-x*q))/(p*q)
  oracle=(1-Fraction(x))/Fraction(p)-(1-Fraction(y))/Fraction(q)
  assert float(diff)==float(oracle)
  return float(diff)
def group_rates(rates,pop,tag='W225'):
 name=dict(main='main_W3',side='side_W3',DNV='weld_DNV_sector')[pop]
 return np.fromfile(rates/('500_'+tag+'_'+name+'.bin'),'<f8').reshape(-1,len(orient(pop)))
def section_labels(base,names):
 return {'main':['M%02d/%d'%(k//10+1,k+1)for k in range(240)],'side':['S%02d/%d'%(k//10+1,k+1)for k in range(720)],'DNV':[n+'/'+str(int(k))for n,k in names]}
def selected(base):
 return set(q.replace('main_','M')for q in json.loads((base/'intervention/rplus_protocol.json').read_bytes())['selected'])
def firstrecord(base,tag):
 file=base/'response'
 a=dict(np.load(file/(tag+'.npz'))); st=a['step']
 h=np.load(file/'hold.npz');r=np.load(file/'retighten.npz')
 hv=np.flatnonzero(h['step']=='HIST_03')[-1]
 j=np.flatnonzero(st=='PATH_01')[-1]
 assert abs(a['time'][j]-1.)<1e-8
 assert sum(abs(a['time']-1.)<1.e-9)==({'D1c':9,'D1d':81}.get(tag[:-1],17))
 end=np.flatnonzero(r['step']=='LOCK')[-1]
 v=np.flatnonzero(abs(a['time']-1.)<1.e-9)
 ans={}
 for lab in ('beam','DNV'):
  b=h[lab][hv:hv+1]
  if tag.endswith('R'):b=np.concatenate([b,r[lab][:end+1]])
  ans[lab]=np.concatenate([b,a[lab]])
 ans['starts']={'complete':0,'locked':len(b)-1,'window':len(b)+j}
 ans['vertex']=v+len(b)
 return ans
def amplitude(q,pop,view):
 i,j=np.triu_indices(len(q),1)
 delta=q[i]-q[j]
 x,y,z=np.moveaxis(delta,-1,0)
 if pop!='DNV':
  r=21.653 if pop=='main' else 12.095
  a=x/(np.pi*r*r)
  k=np.where(a>=0.,1.,-1.)
  w=abs(a)+np.hypot(y,z)/(np.pi*r**3/4.)
  u=np.rad2deg(np.arctan2(k*y,-k*z))
 elif view=='normal':
  w=abs(x);u=w*0.
 else:
  l=(x+y)*.5;d=(x-y)*.5
  w=abs(x);u=w*0.
  for v in [-60.,60.,np.rad2deg(np.arctan2(z,d))/2.,(np.rad2deg(np.arctan2(z,d))/2.)%180.-90.]:
   a=np.deg2rad(2*v);trial=abs(l+d*np.cos(a)+z*np.sin(a))
   take=(abs(v)<=60.)&(trial>w)
   u=np.where(take,v,u);w=np.where(take,trial,w)
 m=w.argmax(axis=0);k=np.arange(q.shape[1])
 return w[m,k],u[m,k],i[m],j[m]
def refine_points(base,V,keys,prior,cs,pop,th,picks,tags=('prior','cap','damage')):
 source=prior['beam'][:,:240]if pop=='main'else prior['beam'][:,240:] if pop=='side'else prior['DNV']
 comp=V['beam'][:,:240]if pop=='main'else V['beam'][:,240:] if pop=='side'else V['DNV']
 for ident in picks[1]:
  scope,group=ident
  if group=='normal' or (group=='sector')!=(pop=='DNV') or (group=='side')!=(pop=='side'):continue
  if pop=='main' and group in ['normal','sector','side']:continue
  memo={}
  for sel,mode in zip(picks,tags):
   orig,point,_,_=sel[ident]
   label,angle=point.rsplit('/',1)
   if (label,angle) not in memo:
    k=keys[pop].index(label)
    v=float(angle)+np.arange(-800,801)*.0001
    if pop=='DNV':v=v[abs(v)<=60.]
    else:v=(v+180)%360-180
    arg=th[k:k+1] if pop=='DNV' else None
    pp=cycles(stress(source[:,k:k+1],pop,v,arg)[:,0],[cs])[0]
    start=V['starts'][scope]
    bb=cycles(stress(comp[start:,k:k+1],pop,v,arg)[:,0],[cs])[0]
    memo[label,angle]=(v,pp,bb)
   v,pp,bb=memo[label,angle]
   beta={'prior':pp,'damage':bb,'cap':pp/(1-bb)}[mode]
   j=beta.argmax()
   assert beta[j]>=orig*(1.-1.e-9)-1.e-21
   if beta[j]>orig:
    sel[ident]=(float(beta[j]),label+'/'+str(round(v[j],6)),float(pp[j]),float(bb[j]))
def run(base,rates,vertices,tag):
 v=firstrecord(base,tag)
 k=base/'intervention/kk_pair'
 cfg=json.loads((k/'sn/curves.json').read_bytes())
 marked=selected(base)
 wkeys=index(base)[2]
 keys=section_labels(base,wkeys)
 th=np.load(base/'histories/W225.npz')['DNV_thickness']
 source=[r for r in rows(vertices)if r['case']==tag[:-1]]
 desc=dict(case=tag[:-1],dlc=source[0]['dlc'],arm=tag[-1],knots=len(source))
 maxima={};heads={};debits={};snap={};peakPrior={};coarse={};rawmax={};verified={};loads=dict(np.load(base/'histories/W225.npz'))
 def control(pop,point):
  if pop=='main':
   ident=point.split('/')[0];return ident[1:] if ident in marked else 'unadjusted'
  return pop
 for pop in ('main','side','DNV'):
  angles=orient(pop);prior=group_rates(rates,pop)
  samples=v['beam'][:,0:240] if pop=='main' else v['beam'][:,240:] if pop=='side' else v['DNV']
  cs=cfg['weld'if pop=='DNV'else pop+'_W3']
  views=['normal','sector'] if pop=='DNV' else [pop]
  for scope,start in v['starts'].items():
   for name in views:
    for data,mode in ([(samples[start:],rawmax),(samples[v['vertex']],verified)] if scope=='window' else [(samples[start:],rawmax)]):
     mag,az,_,_=amplitude(data,pop,name)
     for m,lb in enumerate(keys[pop]):
      code=name if pop=='DNV' else control(pop,lb)
      ident=scope,code
      if ident not in mode or mode[ident][0]<mag[m]:mode[ident]=(float(mag[m]),lb+'/'+str(round(az[m],6)))
  span=max(1,42000//len(angles))
  for i in range(0,samples.shape[1],span):
   z=samples[:,i:i+span]
   sig=stress(z,pop,angles,None if pop!='DNV' else th[i:i+span])
   if pop=='DNV':raw=sig/np.maximum(1.,th[None,i:i+span,None]/25.)**.2
   else:raw=sig
   p=prior[i:i+span]
   for scope,start in v['starts'].items():
    y=sig[start:];inc=cycles(y.reshape(len(y),-1),[cs]).reshape(p.shape)
    assert inc.max()<1 and inc.min()>=0
    for name in views:
     if name=='normal':
      idx=slice(len(angles)//2,len(angles)//2+1)
     else:idx=slice(None)
     r=p[:,idx];a=inc[:,idx]
     w=np.ptp(raw[start:,:,idx],axis=0)
     cap=r/(1-a)
     for m in range(len(p)):
      key=keys[pop][i+m]
      code=name if pop=='DNV' else control(pop,key)
      for sel,data in [(maxima,w),(debits,a),(heads,cap),(peakPrior,r)]:
       j=int(data[m].argmax());angle=float(angles[idx][j]);point=key+'/'+str(round(angle,5))
       ident=scope,code
       if ident not in sel or sel[ident][0]<data[m,j]:sel[ident]=(float(data[m,j]),point,float(r[m,j]),float(a[m,j]))
      if scope=='window':
       vv=np.ptp(raw[v['vertex'],m,idx],axis=0)
       name0=scope,code
       if name0 not in snap or snap[name0][0]<vv.max():snap[name0]=(float(vv.max()),key+'/'+str(round(float(angles[idx][vv.argmax()]),5)))
  for ident in heads:
   if ident not in coarse:coarse[ident]=1./heads[ident][0]
  refine_points(base,v,keys,loads,cs,pop,th,(peakPrior,heads,debits))
 out=[]
 for ident in sorted(maxima):
  scope,grp=ident
  q,p,d,b=heads[ident];v0,pk=rawmax[ident];c,cb,_,_=debits[ident]
  assert abs(v0-maxima[ident][0])<=1.e-6*max(v0,1.e-10)
  if scope=='window':assert abs(verified[ident][0]-snap[ident][0])<=1.e-6*max(verified[ident][0],1.e-10)
  out.append(dict(**desc,scope=scope,group=grp,rangeMPa=v0,rangePoint=pk,gridBlocks=coarse[ident],vertexRangeMPa=verified[ident][0]if scope=='window'else None,damage=c,damagePoint=cb,blocks=1./q,point=p,priorRate=d,initial=b,priorEnd=1./peakPrior[ident][0],maxRate=float(peakPrior[ident][0])))
 return out
def limits(pool,base,out,tags):
 chosen=sorted(t[1:]for t in selected(base));groups=chosen+['unadjusted','side']
 def diff(x,y):return capacity_delta(picked[x],picked[y])
 rows1=[];long=[]
 for tag in tags:
  for view in ['normal','sector']:
   subset=[r for r in pool if r['case']==tag and r['group'] in groups+[view]]
   by={(r['arm'],r['scope'],r['group']):r for r in subset}
   d=dict(case=tag,dlc=subset[0]['dlc'],view=view,knots=subset[0]['knots'])
   end=d['priorEnd']=min(r['priorEnd']for r in subset)
   picked={}
   pristine=dict(initial=0.,priorRate=max(r['maxRate']for r in subset))
   for scope in ['window','locked','complete']:
    for arm in ['H','R']:
     here=[q for q in subset if q['arm']==arm and q['scope']==scope]
     assert len(here)==9
     gov=min(here,key=lambda r:r['blocks'])
     fresh=min([q for q in here if q['group']!='04'],key=lambda r:r['blocks'])
     picked[arm+'_'+scope]=gov
     d[arm+'_'+scope]=gov['blocks'];d[arm+'_'+scope+'_key']=gov['point'];d[arm+'_'+scope+'_charge']=gov['initial']
     d[arm+'_'+scope+'_clear']=min(fresh['blocks'],end)
     if scope=='complete':
      d[arm+'_cost']=capacity_delta(pristine,gov);d[arm+'_budget']=int(math.ceil(gov['blocks']))-1
    d['RminusH_'+scope]=diff('R_'+scope,'H_'+scope)
   d['opCost']=diff('R_locked','R_complete');d['postBenefit']=diff('R_locked','H_complete')
   d['loss']=diff('H_complete','R_complete')
   assert abs(d['loss']-(d['opCost']-d['postBenefit']))<1.e-13
   assert abs(d['loss']-(d['H_complete']-d['R_complete']))<2.e-10
   assert abs(d['postBenefit']-(d['R_locked']-d['H_complete']))<2.e-10
   assert d['H_locked']==d['H_complete']
   d['firstExclusive']=math.ceil(d['R_complete'])if d['R_complete']<d['H_complete']else None
   d['intExclusive']=max(0,math.ceil(d['H_complete'])-math.ceil(d['R_complete']))
   for grp in groups+[view,'adjusted','main']:
    members={'adjusted':chosen,'main':chosen+['unadjusted']}.get(grp,[grp])
    controls=[max([by[arm,'window',c]for c in members],key=lambda v:v['rangeMPa']) for arm in ['H','R']]
    l,r=controls
    long.append(dict(case=tag,dlc=d['dlc'],view=view,knots=d['knots'],group=grp,held=l['rangeMPa'],changed=r['rangeMPa'],Hkey=l['rangePoint'],Rkey=r['rangePoint'],rel=r['rangeMPa']/l['rangeMPa']-1))
   rows1.append(d)
 table(out/'window_populations.csv',pool);table(out/'window_limits.csv',rows1);table(out/'window_comparisons.csv',long)
 return rows1
def analyse(base,rates,vertices,out,tags):
 out.mkdir(exist_ok=True,parents=True)
 pool=[]
 for tag in tags:
  for opt in ['H','R']:
   print(tag+opt,flush=True)
   pool.extend(run(base,rates,vertices,tag+opt))
 return limits(pool,base,out,tags)
if __name__=='__main__':analyse(*[Path(k)for k in sys.argv[1:5]],sys.argv[5:])
