from pathlib import Path
import sys,csv
import numpy as np
from paths import amplitude,section_labels,selected
from probe_fields import paired,orient,stress,cycles,rows,table
def jobs(tag):
 return {'full':('hold','retighten'),'fine':('fineH','fineR')} .get(tag,(tag+'H',tag+'R'))
def contact(base,tag):
 sub=base/'intervention/kk_pair'
 if tag=='single':
  h=np.load(sub/'kkAB_fields.npz')['contact'][15:24,:,:3]
  r=np.load(sub/'kkRplus_fields.npz')['contact'][4:13,:,:3]
 else:
  x,y=(np.load(base/('response/'+q+'.npz')) for q in jobs(tag))
  def take(a,frame=None):
   steps=a['step']
   q=np.flatnonzero(np.char.startswith(steps,'TEST1_'))
   assert np.array_equal(q,np.arange(q[0],len(steps)))
   p=a['patch']
   if q[0]:return p[q[0]-1:]
   assert frame is not None
   return np.concatenate([frame[None],p])
  h=take(x,np.load(base/'response/hold.npz')['patch'][15] if tag in ('fine','tight')else None)
  r=take(y)
 return h,r
def components(v,pop,angle):
 t=np.deg2rad(angle);c,s=np.cos(t),np.sin(t)
 if pop=='DNV':return v[:,0]*c*c,v[:,1]*s*s+v[:,2]*2*s*c
 r=21.653 if pop=='main' else 12.095
 return v[:,0]/(np.pi*r*r),(v[:,1]*s-v[:,2]*c)/(np.pi*r**3/4)
def profile(a,pop,angle):
 x,y=components(a,pop,angle)
 z=x+y;i=int(z.argmax());j=int(z.argmin())
 return dict(rangeMPa=z[i]-z[j],iMax=i,iMin=j,axial=x[i]-x[j],bending=y[i]-y[j])
def mechanics(base,out,tags):
 out.mkdir(exist_ok=True,parents=True)
 selectedNames=selected(base)
 setup=base/'intervention'
 g=rows(setup/'patch_geometry.csv')
 ref=rows(setup/'bolt_inputs.csv')
 order=rows(setup/'kk_pair/section_keys.csv')
 byid={a['bolt_id']:a for a in ref}
 bolts=[z['bolt_id']for z in order]
 k=np.array([int(z['element'])-1+(240 if z['instance']=='LS1-1'else 0) for z in order])
 assert len(k)==96 and len(set(k))==96
 names=[s.replace('main_','M').replace('side_','S')for s in bolts]
 active=np.array([s in selectedNames for s in names])
 near=np.array([z['nearest_main'].replace('main_','M')for z in g]);sectors=np.isin(near,list(selectedNames))
 xy=np.array([[float(z['x']),float(z['y'])]for z in g])
 weights=np.array([float(z['tributary_area_mm2'])for z in g]);w=weights/sum(weights)
 gu=np.array([float(byid[t]['U_axial_N'])for t in bolts])
 g0=np.array([float(byid[t]['H_axial_N'])for t in bolts])
 pres=np.load(setup/'pressure_inputs.npz')
 ph0=pres['HenvP'][pres['Henvq']==0][0]
 local=np.zeros(len(near))
 for i in np.flatnonzero(active):
  inside=near==names[i]
  local[inside]=ph0[inside]*(gu[i]-g0[i])/(weights[inside]@ph0[inside])
 rms=lambda z:np.sqrt(w@(z*z if z.ndim==1 else (z*z).sum(axis=1)))
 forces=[];parts=[];envelopes=[];differences=[];control=[];traces=[];areas=[];pmap=[];uncertainty=[];angular=[]
 for tag in tags:
  bundle,wkeys=paired(base,tag)
  keys=section_labels(base,wkeys)
  _,h,a,r=bundle
  pa,pb=contact(base,tag)
  assert len(pa)==len(h['beam'])==len(pb)==len(r['beam']) and pa.shape[1:]==(5358,3)
  x=h['beam'][0,k,0];y=r['beam'][0,k,0];diff=y-x
  assert active.sum()==6 and diff[active].min()>0.
  for j,t in enumerate(bolts):
   forces.append(dict(case=tag,bolt=names[j],angle=float(byid[t]['angle_xy_deg']),section=k[j]+1-(240 if k[j]>=240 else 0),selected=int(active[j]),held=x[j],adjust=a['beam'][-2,k[j],0],locked=y[j],change=diff[j],uniform=gu[j]))
  dp=pb[0,:,0]-pa[0,:,0]
  for i,q in enumerate(dp):pmap.append(dict(case=tag,node=g[i]['node'],x=xy[i,0],y=xy[i,1],delta=q,sector=local[i],nearest=near[i],weight=weights[i]))
  qhist=np.interp(np.linspace(0,8,len(pa)),[0,2,6,8],[0.,.25,-.25,0.])
  for j,v in enumerate(qhist):
   d=pb[j]-pa[j]
   areas.append(dict(case=tag,frame=j,q=v,Harea=w[pa[j,:,0]>.001].sum(),Rarea=w[pb[j,:,0]>.001].sum(),pressure=rms(d[:,0]),shear=rms(d[:,1:]),pressureIncrement=rms(d[:,0]-dp),tangentIncrement=rms((pb[j]-pb[0]-pa[j]+pa[0])[:,1:]),areaH=weights@pa[j,:,0],areaR=weights@pb[j,:,0]))
  parts.append(dict(case=tag,frames=len(pa),targetN=diff[active].sum(),minN=diff[active].min(),maxN=diff[active].max(),rmsN=np.sqrt(np.mean((y-gu)**2)),targetResidualN=abs(y-gu)[active].max(),pressureMPa=rms(dp),outside=(weights[~sectors]@abs(dp[~sectors]))/(weights@abs(dp)),weightedErrorMPa=rms(dp-local),support=np.sum(weights[~sectors])))
  source={lab:np.concatenate([h[lab][:1],a[lab]])for lab in ['beam','DNV']}
  for pop in ['main','side','DNV']:
   def take(z):
    if pop=='DNV':return z[pop]
    return z['beam'][:,:240] if pop=='main' else z['beam'][:,240:]
   held,action,rr=map(take,(h,source,r))
   for direction in (['normal','sector'] if pop=='DNV' else [pop]):
    for arm,data in [('H',held),('R',rr),('adjustment',action)]:
     mag,u,ma,mi=amplitude(data,pop,direction)
     for j,key in enumerate(keys[pop]):
      envelopes.append(dict(case=tag,arm=arm,view=direction,key=key,angle=u[j],rangeMPa=mag[j],first=ma[j],last=mi[j]))
     groups={direction:np.arange(len(mag))}
     if pop!='DNV':
      for j in range(len(mag)//10):
       groups[keys[pop][j*10].split('/')[0]]=np.arange(j*10,(j+1)*10)
      if pop=='main':groups['six']=np.concatenate([groups[s]for s in sorted(selectedNames)])
     for name,indices in groups.items():
      j=indices[mag[indices].argmax()]
      t=profile(data[:,j],pop,u[j])
      assert abs(t['rangeMPa']-mag[j])<1.e-11
      control.append(dict(case=tag,arm=arm,group=name,point=keys[pop][j],angle=u[j],**t))
   pts={'main':[(39,-141.4157),(40,-167.5),(40,12.5),(180,-132.5)],'side':[(589,57.097)],'DNV':[(wkeys.index(['TC1-18',0]),-21.466),(wkeys.index(['TC1-18',0]),0.),(wkeys.index(['TC1-15-2',1]),-10.)]}
   for j,angle in pts[pop]:
    dur=[]
    for arm,prefix in [('H',held),('R',rr),('adjustment',action)]:
     seq=prefix[:,j];ax,be=components(seq,pop,angle)
     for sid,(v1,v2) in enumerate(zip(ax,be)):
      traces.append(dict(case=tag,population=pop,point=keys[pop][j],angle=angle,arm=arm,state=sid,q=qhist[sid] if arm!='adjustment'else 0.,first=v1,second=v2,sigma=v1+v2))
     info=profile(seq,pop,angle);dur.append(info['rangeMPa'])
     differences.append(dict(case=tag,point=keys[pop][j],angle=angle,arm=arm,**info))
    if pop!='DNV':
     err=[]
     for seq in [held[:,j],rr[:,j]]:
      u=np.abs(np.spacing(seq.astype('<f4')).astype(float))/2.
      r0=21.653 if pop=='main' else 12.095
      g0a=np.deg2rad(angle)
      err.append(2.*np.max(u[:,0]/(np.pi*r0*r0)+(abs(np.sin(g0a))*u[:,1]+abs(np.cos(g0a))*u[:,2])/(np.pi*r0**3/4)))
     uncertainty.append(dict(case=tag,point=keys[pop][j],angle=angle,H=dur[0],R=dur[1],delta=dur[1]-dur[0],floatHalfStepBound=sum(err)))
   if pop=='main':
    xx=np.arange(-180,180,.25)
    for arm,armdata in [('H',held),('R',rr)]:
     vr=stress(armdata[:,40:41],pop,xx)[:,0]
     for t,s in zip(xx,np.ptp(vr,axis=0)):angular.append(dict(case=tag,arm=arm,angle=t,rangeMPa=s))
 for name,data in zip(['forces','redistribution','sections','conditions','extrema','histories','pressure','locations','resolution','opposite'],[forces,parts,envelopes,differences,control,traces,areas,pmap,uncertainty,angular]):
  table(out/(name+'.csv'),data)
 print('Redistribution',parts,flush=True)
if __name__=='__main__':mechanics(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
