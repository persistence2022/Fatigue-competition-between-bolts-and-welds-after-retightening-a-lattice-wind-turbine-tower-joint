from phase import *
import pandas as pd
def evaluate(rates,out,skip=1,phase=1,units=500):
 scale=10000//units;lim=180*scale
 out.mkdir(parents=True,exist_ok=True)
 xy=[];rows=[];details=[];counts=[];stages=[]
 centres=np.arange(-180,180,2.5)
 ex=[.75,.9,.95,.97,.98,.99,.995,.999]
 pairs=[('W225','U'),('W225','W225'),('L0','H0'),('L1','H1'),('L0','L0'),('L1','L1')]
 sh=skip*phase;assert (25000//units)%sh==0
 step=sh/scale;unit=np.arange(-lim,lim,sh,dtype=int);m=len(unit);centred=unit/scale
 tau=1.10+1.e-12
 for a,b in pairs:
  p,q=[load(t,'main_W3',rates,skip,units)for t in (a,b)]
  s,v=[load(t,'side_W3',rates,skip,units)for t in (a,b)]
  w,u=[load(t,'weld_DNV_normal',rates,skip,units)for t in (a,b)]
  for x in ex:
   n=x/max(p.max(),s.max(),w.max())
   O=min(1/np.max(v/(1-n*s)),1/np.max(u/(1-n*w)))
   h,f=htimes(p,q,n)
   h=h[:,::phase];assert h.shape==(24,m)
   for k in [0,1,11,m//2,m-1]:
    brute=1/(np.roll(q,-int(unit[k]//skip),axis=2)/(1-n*p)).max((1,2))
    assert np.array_equal(h[:,k],brute)
   mn=h.min(1);mx=h.max(1)
   bounds=np.array([min(f[j],O,np.delete(mx,j).min())/min(mn[j],O,np.delete(mx,j).min())for j in range(24)])
   j=int(bounds.argmax()) if bounds.max()>1+1e-12 else int(p.max((1,2)).argmax())
   comp=np.arange(24)!=j
   def grade(k,rad):
    ix=np.flatnonzero(abs((unit-int(round(k*scale))+lim)%(2*lim)-lim)<=round(rad*scale))
    assert len(ix)>0
    values=h[:,ix]
    L=values.min(1);H=values.max(1)
    return ix,L,H
   def ratio(y,t):
    g=min(O,y[comp].min())
    return min(f[j],g)/min(t,g)
   g0=ratio(mn,mx[j])
   for rad in [0,15,45]:
    scores=np.zeros(24,int);post=obs=0
    for centre in centres:
     ix,L,H=grade(centre,rad)
     allgain=ratio(L,H[j])
     v24=np.full((24,24),mn)
     np.fill_diagonal(v24,L)
     target=np.full(24,mx[j]);target[j]=H[j]
     cap=np.minimum(O,v24[:,comp].min(1))
     vector=np.minimum(f[j],cap)/np.minimum(target,cap)
     assert vector.min()>=g0-1e-12 and vector.max()<=allgain+1e-12
     scores+=vector>tau;post+=int(vector.max()>tau);obs+=int(allgain>tau)
     cond=[];necessary=[];choices=[]
     for flag in [False,True]:
      tj=H[j] if flag else mx[j]
      need=comp & (mn<=tj*tau)
      y=mn.copy();mask=np.zeros(24,dtype=bool);mask[j]=flag
      while ratio(y,tj)<=tau and min(f[j],O)>tau*tj:
       k=int(np.argmin(np.where(comp,y,np.inf)))
       if mask[k]:break
       mask[k]=True;y[k]=L[k]
      good=(ratio(y,tj)>tau)
      assert good==(min(f[j],O)>tj*tau and np.all(L[need]>tj*tau))
      if good:assert np.array_equal(mask&comp,need)
      cond.append(int(mask.sum())if good else 25);necessary.append(need.copy());choices.append(mask.copy())
     numbers=min(cond);numbers=numbers if numbers<25 else -1
     assert (numbers==0)==(g0>tau) and (numbers!=-1)==(allgain>tau) and (numbers in [0,1])==(vector.max()>tau)
     base=dict(old=a,future=b,x=x,radius=rad,centre=centre,target=j+1)
     rows.append(dict(**base,none=g0,targetOnly=vector[j],bestOne=vector.max(),oneId=int(vector.argmax()+1) if vector.max()>g0 else 0,allKnown=allgain,minSensors=numbers,oneSiteMask=sum(1<<int(s)for s in np.flatnonzero(vector>tau))))
     if a==b=='L1' and x==.9 and rad==0 and abs(centre)==150:
      needed=necessary[1].copy();mask=needed.copy();mask[j]=True
      for ib in range(24):
       details.append(dict(**base,bolt_id=ib+1,is_target=ib==j,necessary_competitor=bool(needed[ib]),demand=1.1*H[j],min_unknown=mn[ib],min_reported=L[ib],max_unknown=mx[ib],max_reported=H[ib],margin_unknown=mn[ib]-1.1*H[j],margin_reported=L[ib]-1.1*H[j],unknown_min_phase_deg=centred[h[ib].argmin()],report_min_phase_deg=centred[ix[h[ib,ix].argmin()]],target_measured_branch=1))
      def witness(sub):
       phi=np.empty(24,int)
       for b0 in range(24):
        span=ix if sub[b0] else np.arange(m)
        phi[b0]=span[np.argmax(h[b0,span]) if b0==j else np.argmin(h[b0,span])]
       value=h[np.arange(24),phi]
       ratio0=min([f[j],O,*value[comp]])/min(O,min(value))
       assert abs(ratio0-ratio(np.where(sub,L,mn),H[j]if sub[j]else mx[j]))<1e-12
       return ratio0,phi
      basis=np.flatnonzero(mask);n_pass=0
      for q0 in range(1<<len(basis)):
       sub=np.zeros(24,dtype=bool);sub[basis]=(q0>>np.arange(len(basis)))%2==1
       if ratio(np.where(sub,L,mn),H[j]if sub[j]else mx[j])>tau:n_pass+=1
      for i in [-1,*basis]:
       sub=mask.copy()
       if i>=0:sub[i]=False
       g,phi=witness(sub)
       stages.append(dict(**base,removed=i+1,observed=' '.join(map(str,np.flatnonzero(sub)+1)),gain=g,passes=int(g>tau),shifts=' '.join('%.6g'%t for t in centred[phi]),trial_count=1<<len(basis),passing_count=n_pass))
      for width in sorted(set(np.r_[np.arange(0,45.1,2.5),np.arange(0,2.501,step)].round(3))):
       ql,vv,pp=grade(centre,width)
       xy.append(dict(centre=centre,radius=width,whole=ratio(vv,pp[j]),seven=ratio(np.where(mask,vv,mn),pp[j]),unmeasured_target=ratio(vv,mx[j])))
    who=int(np.argmax(scores));who=j if scores[j]==scores[who]else who
    counts.append(dict(old=a,future=b,x=x,radius=rad,target=j+1,chosen=who+1,noReading=144*int(g0>tau),targetOnly=int(scores[j]),fixedLocation=int(scores[who]),reportWise=post,allReported=obs,**{'bolt%02d'%(k+1):int(g)for k,g in enumerate(scores)}))
  print(a,b,'reports',len(rows),flush=True)
 assert len(rows)==20736 and len(counts)==144
 for tag,part in [('sensor_direct',rows),('sensor_counterexample_points',details),('sensor_report_precision',xy),('sensor_witness',stages),('reading_locations',counts)]:table(out/(tag+'.csv'),part)
 d=pd.DataFrame(rows);r=pd.DataFrame(counts)
 print(d.minSensors.value_counts().sort_index().to_dict())
 print(r[['noReading','targetOnly','fixedLocation','reportWise','allReported']].sum().to_dict())
 print(r.filter(regex=r'^bolt').sum().nlargest(3).to_dict())
 print(d[d.minSensors==d.minSensors.max()].head(4).to_string(index=False))
if __name__=='__main__':evaluate(Path(sys.argv[1]),Path(sys.argv[2]),*[int(x) for x in sys.argv[3:]])
