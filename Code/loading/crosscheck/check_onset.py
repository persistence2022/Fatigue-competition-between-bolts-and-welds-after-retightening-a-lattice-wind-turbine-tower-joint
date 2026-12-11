from pathlib import Path
import csv,hashlib,json,math,platform
from decimal import Decimal,localcontext
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
root=out.parents[1]
stage=out.parents[1];source=root/'primary_tables/spatial180_vs_uniform30'
src={}
def rates(name):
 p=source/(name+'_matched_points.csv.gz')
 with p.open('rb') as f:src[p.name]=hashlib.file_digest(f,'sha256').hexdigest()
 d=pd.read_csv(p,usecols=[0,1,2],float_precision='round_trip')
 assert d.columns.tolist()==['material_key','D_before','D_after']
 assert d.material_key.is_unique and (d.iloc[:,1:].to_numpy()>0).all()
 return d
m=rates('main_W3');side=rates('side_W3')
pk=[json.loads(k) for k in m.material_key];nsh=24;nsec=10;na=144
order=sorted(range(len(pk)),key=lambda i:tuple(pk[i]));m=m.iloc[order].reset_index(drop=True)
pk=[pk[i] for i in order];shape=(nsh,nsec,na);p=m.D_after.to_numpy().reshape(shape);u=m.D_before.to_numpy().reshape(shape)
grid=np.arange(-180,180,2.5)
assert len(m)==np.prod(shape) and all(pk[(b*nsec+e)*na+h][0]==f'main_{b+1:02d}' and pk[(b*nsec+e)*na+h][-1]==grid[h] for b in range(nsh) for e in range(nsec) for h in range(na))
assert all(len({tuple(k[:-1]) for k in pk[i:i+na]})==1 for i in range(0,len(pk),na))
pstar=float(p.max());peak=m.iloc[int(p.argmax())]
p4=p[3]/pstar;u4=u[3]



side_id=side.D_before.idxmax();v=side.loc[side_id]
side_ends=np.array([1/v.D_before,(1-v.D_after/pstar)/v.D_before])
not4=np.arange(nsh)!=3
main_start=1/u[not4].max(2)
main_end=(1-p[not4].max(2)/pstar)/u[not4].max(2)
assert np.all(main_start>side_ends[0]) and np.all(main_end>side_ends[1])
fresh=1/u4.max()
assert fresh>side_ends.max()
sumrows=[];rr=[];caps=[];topology=[];direct_probe_max=0.;minimum_step=1.
max_bracket_root=0.;max_age_nonidentical=0.;division_margin=0.;critical_decimal=None
with localcontext() as ctx:
 ctx.prec=50
 for weld in ['DNV_sector','DNV_normal','IIW_sector','IIW_normal']:
  w=rates('weld_'+weld+'_characteristic')
  pop=pd.concat([side,w],ignore_index=True)
  assert max(w.D_after.max(),side.D_after.max())<pstar


  initial=1/pop.D_before.to_numpy()
  remaining=(1-pop.D_after.to_numpy()/pstar)/pop.D_before.to_numpy()
  idx=np.lexsort((remaining,initial))
  keep=idx[remaining[idx]<np.r_[np.inf,np.minimum.accumulate(remaining[idx][:-1])]]
  bounds=np.column_stack([initial[keep],remaining[keep]])
  for row,vv in zip(keep,bounds):caps.append(dict(weld=weld,material_key=pop.material_key.iloc[row],horizon_x0=vv[0],horizon_x1=vv[1]))


  for tau in [1.,1.05,1.1,1.25,1.5]:
   starts=[]
   for tick,theta in enumerate(grid):
    future=u4[:,(np.arange(na)+int(theta/2.5))%na]
    lower=np.zeros_like(p4);upper=np.ones_like(p4);valid=np.ones_like(p4,dtype=bool)
    for b,e in bounds:
     g0=e*future-tau*(1-p4)
     g1=b*future-tau
     slope=g1-g0
     root0=np.zeros_like(g0);np.divide(-g0,slope,out=root0,where=slope!=0)
     lower=np.where(slope>0,np.maximum(lower,root0),lower)
     upper=np.where(slope<0,np.minimum(upper,root0),upper)
     valid &= (slope!=0)|(g0>0)
    valid &= lower<upper
    assert valid.any()
    intervals=sorted(zip(lower[valid].tolist(),upper[valid].tolist()))
    zlo,zhi=intervals[0];assert zlo==0
    touches=0;inside=0;maxsep=-np.inf
    for low,high in intervals[1:]:

     if low>0:
      maxsep=max(maxsep,low-zhi)
      if low==zhi:touches+=1
      assert low<zhi,'Gap for '+str((weld,tau,theta,low,zhi))
      inside+=1
     zhi=max(zhi,high)
    assert 0<zhi<1 and touches==0
    onset=1-zhi;K=min(e+zhi*(b-e) for b,e in bounds)
    key=tuple(np.unravel_index(np.argmax(np.where(valid,upper,-np.inf)),upper.shape))
    def excess(z):
     hh=np.min((1-p4+z*p4)/future)

     KK=np.min(bounds[:,1]+z*(bounds[:,0]-bounds[:,1]))
     return KK/hh-tau
    eps=min(1e-8,zhi/10,(1-zhi)/10);vminus,vplus=excess(zhi+eps),excess(zhi-eps)
    assert vminus<0 and vplus>0
    minimum_step=min(minimum_step,eps)
    worst=abs(excess(zhi));direct_probe_max=max(direct_probe_max,worst)
    assert worst<1e-9


    lo=0.;hi=1.
    for _ in range(48):
     mid=(lo+hi)/2
     if excess(mid)>0:lo=mid
     else:hi=mid
    berror=abs(zhi-(lo+hi)/2)
    assert berror<5e-14
    max_bracket_root=max(max_bracket_root,berror)
    k0=3*nsec*na+key[0]*na+key[1];k1=3*nsec*na+key[0]*na+(key[1]+int(theta/2.5))%na
    if weld=='IIW_sector' and tau==1.1 and theta==-177.5:

     ix=np.argmin(bounds[:,1]+zhi*(bounds[:,0]-bounds[:,1]));active=keep[ix]
     D=lambda value:Decimal(str(value))

     def orig(group):
      return pd.read_csv(source/(group+'_matched_points.csv.gz'),dtype=str,usecols=[0,1,2]).set_index('material_key')
     md=orig('main_W3');wd=orig('weld_'+weld+'_characteristic') if active>=len(side) else orig('side_W3')
     P0=D(md.loc[peak.material_key,'D_after'])
     pt=D(md.loc[m.material_key[k0],'D_after'])/P0;ut=D(md.loc[m.material_key[k1],'D_before'])
     kkey=pop.material_key[active];po=D(wd.loc[kkey,'D_after'])/P0;uo=D(wd.loc[kkey,'D_before'])
     kk=(1-po)/uo
     zz=(kk*ut-D(tau)*(1-pt))/(D(tau)*pt-ut*po/uo)
     assert abs(float(zz)-zhi)<1e-14
     critical_decimal=dict(z=str(zz),x=str(1-zz),blocks=str((1-zz)/P0),window_blocks=str(zz/P0),peak_history_key=peak.material_key,threshold_history_key=m.material_key[k0],threshold_future_key=m.material_key[k1],competing_key=kkey)
    section,angle=key
    rr.append(dict(weld=weld,tau=tau,shift=theta,onset=onset,blocks=onset/pstar,cap=K,error_at_root=worst,bisect_z_error=berror,cap_over_old04_minus_tau_before=vminus,cap_over_old04_minus_tau_after=vplus,joint_gain_minus_tau_before=max(1.-tau,vminus),joint_gain_minus_tau_after=max(1.-tau,vplus),history_key=m.material_key[k0],future_key=m.material_key[k1],n_fibre_intervals=len(intervals),n_with_nonzero_lower=inside))
    starts.append(onset)
   for radius in np.arange(0,182.5,2.5):
    z=np.array(starts)[np.abs(grid)<=radius]
    sumrows.append(dict(weld=weld,tau=tau,radius=radius,possible=z.min(),guaranteed=z.max(),windowBlocks=(1-z.max())/pstar))
def check(data,file,keys,tolerances):
 calc=pd.DataFrame(data)
 actual=pd.read_csv(stage/'results'/file,float_precision='round_trip')
 join=actual.merge(calc,on=keys,suffixes=('_MATLAB','_independent'),validate='1:1')
 assert len(join)==len(actual)==len(calc)
 err={}
 for v,atol in tolerances.items():
  diff=abs(join[v+'_MATLAB']-join[v+'_independent'])
  err[v]=float(diff.max());assert err[v]<=atol,(v,err[v],atol)
 return err

phase_err=check(rr,'phase_onset.csv',['weld','tau','shift'],dict(onset=2e-14,blocks=5e-8,cap=5e-8))
robust_err=check(sumrows,'robust_onset.csv',['weld','tau','radius'],dict(possible=2e-14,guaranteed=2e-14,windowBlocks=5e-8))
assert len(rr)==2880 and len(sumrows)==1460 and critical_decimal is not None
pd.DataFrame(rr).to_csv(out/'age_direct.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(sumrows).to_csv(out/'robust_direct.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(caps).to_csv(out/'competitor_domination.csv',index=False,encoding='utf-8-sig')
result=dict(registration='Retrospective arithmetic check of fixed candidate and settings',python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,pstar=pstar,peak=peak.material_key,peak_time_blocks=1/pstar,side_upper_bound_key=v.material_key,side_lifetime_at_x0_x1=side_ends.tolist(),all_other_main_lower_bound_at_x0_x1=[float(main_start.min()),float(main_end.min())],min_relative_other_main_to_side_at_x0_x1=[float((main_start/side_ends[0]).min()),float((main_end/side_ends[1]).min())],new04_horizon=fresh,phase_check=phase_err,robust_check=robust_err,membership_bisection_abs_max=max_bracket_root,root_residual_ratio_minus_tau_abs_max=direct_probe_max,smallest_signed_probe_dx=minimum_step,single_growth_interval_count=len(rr),positive_fibre_intervals_crossing_interior_z0=int(sum(r['n_with_nonzero_lower'] for r in rr)),critical_full_circle_10pct=critical_decimal,source_sha256=src,compared_outputs_sha256={name:hashlib.sha256((stage/'results'/name).read_bytes()).hexdigest() for name in ['phase_onset.csv','robust_onset.csv']})
(out/'age_receipt.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),'utf-8')
print(json.dumps(result,ensure_ascii=False,indent=2))
