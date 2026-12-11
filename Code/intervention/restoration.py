from pathlib import Path
import sys,hashlib,json,re
import numpy as np
import pandas as pd
o=Path(__file__).resolve().parent;p=o/'kk_pair'
load=lambda f:pd.read_csv(p/(f+'.csv'))
smoke='--smoke' in sys.argv
cfg=json.loads((o/'rplus_protocol.json').read_text('utf8'))
keys=load('section_keys')
bk=load('kkAB_beam_keys')
wk=load('kkAB_weld_keys')
geom=pd.read_csv(o/'patch_geometry.csv')
A=geom.tributary_area_mm2.to_numpy();w=A/A.sum()
baseline=pd.read_csv(o/'bolt_inputs.csv').set_index('bolt_id').loc[keys.bolt_id]
weak=list(baseline[baseline.weak_sector].index)
assert set(weak)==set(cfg['selected'])
sectors=geom.nearest_main.isin(weak).to_numpy()
Qdata=np.load(o/'pressure_inputs.npz')
x0=Qdata['UenvP'][Qdata['Uenvq']==0][0]
extra=np.zeros(len(w))
H0=Qdata['HenvP'][Qdata['Henvq']==0][0]
for r in pd.read_csv(o/'normal_transfer.csv').itertuples():
    sel=geom.nearest_main==r.bolt
    extra[sel]=H0[sel]*r.added_normal_N/r.pre_normal_N
axis=['instance','element','integration_point','bolt_id']
at=bk.set_index(axis).index.get_indexer(keys.set_index(axis).index)
assert np.min(at)>=0 and len(set(at))==96
F=load('kkAB_frames')
K=np.load(p/'kkAB_fields.npz')
home=F[(F.step=='HIST_03')&(F.time==1)].index[0]
test=F[F.step.str.startswith('TEST1_')]
ia=np.r_[home,test.index.to_numpy()]
arm={name:K[name][ia]for name in ['beam','contact','weld']}
if smoke:
    changed={name:np.concatenate([v[:1],v],axis=0) for name,v in arm.items()}
    steps=pd.concat([pd.DataFrame([['ADJUST',1,1,1.],['LOCK',1,1,1.]],columns=['step','frame','increment','time']),test],ignore_index=True)
else:
    cmd=(p/'kkRplus.inp').read_text('ascii');old=(p/'kkAB.inp').read_text('ascii')
    assert cmd[cmd.index('*Step, name=TEST1_04'):]==old[old.index('*Step, name=TEST1_04'):old.index('*Step, name=TEST2_07')]
    cards=load('restart_records')
    row=cards[(cards['case']=='kkRplus')&(cards.step==7)&(cards.increment==4)]
    assert len(row)==1 and re.search(r'STEP\s+7\s+INCREMENT\s+4\s+HAS BEEN FOUND ON THE RESTART FILE',row.iloc[0].source_record)
    assert re.search(r'(?i)\*Restart,\s*read,\s*step=7,\s*inc=4,\s*end step',cmd)
    assert load('kkRplus_beam_keys').equals(bk) and load('kkRplus_weld_keys').equals(wk)
    assert np.array_equal(K['node_ids'],geom.node)
    W=np.load(p/'kkRplus_fields.npz')
    assert np.array_equal(W['node_ids'],geom.node)
    changed={name:W[name]for name in ['beam','contact','weld']}
    steps=load('kkRplus_frames')
target=steps[steps.step.str.startswith('TEST1_')]
assert len(test)==len(target)==8
assert np.array_equal(test.step.to_numpy(),target.step.to_numpy())
assert np.allclose(test.time,target.time,atol=1e-8,rtol=0)
adjust=steps[(steps.step=='ADJUST')&(steps.time==1)].index[0]
lock=steps[(steps.step=='LOCK')&(steps.time==1)].index[0]
assert lock+1==min(target.index)
ridx=np.r_[lock,target.index.to_numpy()]
rest={name:seq[ridx]for name,seq in changed.items()}
act={name:np.concatenate([arm[name][:1],seq[:lock+1]],axis=0) for name,seq in changed.items()}
qq=np.array([0.,.125,.25,.125,0.,-.125,-.25,-.125,0.])

def toq(step,time):
    if '04'in step:return time*.25
    if '05'in step:return .25-time*.5
    if '06'in step:return -.25+time*.25
    raise ValueError(step)
assert np.max(abs(qq[1:]-[toq(x.step,x.time) for x in test.itertuples()]))<1.e-8
def write(name,z):
    if not smoke:pd.DataFrame(z).to_csv(p/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.17g')
def rms(z):
    return np.sqrt(w@(z*z if z.ndim==1 else np.sum(z*z,axis=1)))
def stat(arr):
    return np.max(abs(arr))
def stress(x,key):
    if key=='weld':
        a=np.deg2rad(np.arange(-60.,60.001,2.5))
        return x[:,:,0,None]*np.cos(a)**2+x[:,:,1,None]*np.sin(a)**2+2*x[:,:,2,None]*np.sin(a)*np.cos(a)
    a=np.deg2rad(np.arange(-180.,180.,2.5))
    r=21.653 if key=='main'else 12.095
    return x[:,:,0,None]/(np.pi*r**2)+(x[:,:,3,None]*np.sin(a)-x[:,:,4,None]*np.cos(a))/(np.pi*r**3/4)
def forcegroup(key):
    return 'selected' if key in weak else ('retained_main'if key.startswith('main')else 'side')
forces=[];timeforce=[];stages=[];summary=[];byid=[];material={};contact=[]
BF=arm['beam'][:,at,0];RF=rest['beam'][:,at,0];TF=act['beam'][:,at,0];Y=baseline.U_axial_N.to_numpy()
masks=np.array([forcegroup(s)for s in keys.bolt_id])
for j,key in enumerate(keys.bolt_id):
    inc=RF[0,j]-BF[0,j];adj=changed['beam'][adjust,at[j],0]
    forces.append(dict(bolt_id=key,group=masks[j],angle_deg=baseline.iloc[j].angle_xy_deg,element=keys.element.iloc[j],H_before_N=BF[0,j],
                       target_or_U_reference_N=Y[j],adjust_N=adj,lock_N=RF[0,j],delta_lock_N=inc,
                       lock_minus_U_N=RF[0,j]-Y[j],lock_minus_adjust_N=RF[0,j]-adj,
                       target_relative_error=(RF[0,j]-Y[j])/Y[j]if key in weak else np.nan,
                       hold_probe_range_N=np.ptp(BF[:,j]),restored_probe_range_N=np.ptp(RF[:,j]),
                       hold_end_N=BF[-1,j],restored_end_N=RF[-1,j],R_return_error_N=RF[-1,j]-RF[0,j]))
    for ii,z in enumerate(TF[:,j]):
        timeforce.append(dict(bolt_id=key,group=masks[j],state=ii,step='PRE'if ii==0 else steps.iloc[ii-1].step,step_time=0. if ii==0 else steps.iloc[ii-1].time,axial_N=z))
for g in ['selected','retained_main','side']:
    use=masks==g
    change=RF[0,use]-BF[0,use]
    stages.append(dict(group=g,bolts=int(use.sum()),sum_H_N=BF[0,use].sum(),sum_R_N=RF[0,use].sum(),total_change_N=change.sum(),
                       median_change_N=np.median(change),minimum_change_N=change.min(),maximum_change_N=change.max(),
                       max_abs_change_N=stat(change),n_increase=int(np.sum(change>0)),n_decrease=int(np.sum(change<0)),
                       min_lock_N=RF[0,use].min(),max_lock_N=RF[0,use].max(),
                       rms_deviation_U_N=np.sqrt(np.mean((RF[0,use]-Y[use])**2))))
write('Rplus_forces',forces);write('Rplus_force_path',timeforce);write('Rplus_group_force',stages)
for j,q in enumerate(qq):
    h=arm['contact'][j];r=rest['contact'][j];dp=r[:,0]-h[:,0];shear=r[:,1:3]-h[:,1:3]
    gaps=np.isfinite(h[:,3])&np.isfinite(r[:,3])
    openH=(h[:,3]>1.e-5)&gaps;openR=(r[:,3]>1.e-5)&gaps
    contact.append(dict(sample=j,q=q,coverage_area=w[gaps].sum(),
        pressure_integral_H_N=A@h[:,0],pressure_integral_R_N=A@r[:,0],pressure_integral_delta_N=A@dp,
        native_Fz_H_N=-h[:,11].sum(),native_Fz_R_N=-r[:,11].sum(),native_delta_Fz_N=-np.sum(r[:,11]-h[:,11]),
        active_H=w[h[:,0]>.001].sum(),active_R=w[r[:,0]>.001].sum(),opening_H_full_area=w[openH].sum(),opening_R_full_area=w[openR].sum(),
        delta_opening_max_mm=stat(h[gaps,3]-r[gaps,3]),pressure_rms_change_MPa=rms(dp),shear_rms_change_MPa=rms(shear),
        pressure_increment_change_MPa=rms(dp-(rest['contact'][0,:,0]-arm['contact'][0,:,0])),
        shear_increment_change_MPa=rms(shear-(rest['contact'][0,:,1:3]-arm['contact'][0,:,1:3])),
        uniform_reference_discrepancy_MPa=rms(r[:,0]-x0) if j==0 else np.nan,sector_addition_error_MPa=rms(dp-extra)if j==0 else np.nan,
        outside_weak_signed_N=A[~sectors]@dp[~sectors],weak_signed_N=A[sectors]@dp[sectors],
        outside_weak_share_abs=np.sum(A[~sectors]*abs(dp[~sectors]))/max(1e-30,np.sum(A*abs(dp)))))
write('Rplus_contact_probe',contact)
p0=arm['contact'][0,:,0];p1=rest['contact'][0,:,0]
patch=geom[['node','x','y','tributary_area_mm2','nearest_main']].copy()
patch['selected_sector']=sectors;patch['pressure_H_MPa']=p0;patch['pressure_R_MPa']=p1;patch['pressure_U_MPa']=x0
patch['actual_change_MPa']=p1-p0;patch['additive_model_MPa']=extra;patch['error_MPa']=p1-p0-extra
write('Rplus_field',patch)
for kind in ['main','side','weld']:
    if kind=='weld':
        names=wk.hotspot.to_numpy();sub=wk.station.to_numpy();angles=np.arange(-60.,60.001,2.5)
        ua,va,da=arm['weld'],rest['weld'],act['weld']
    else:
        mask=bk.bolt_id.str.startswith(kind).to_numpy();names=bk.bolt_id[mask].to_numpy();sub=bk.element[mask].to_numpy()
        angles=np.arange(-180.,180.,2.5);ua,va,da=[d['beam'][:,mask]for d in [arm,rest,act]]
    sh,sr,sa=stress(ua,kind),stress(va,kind),stress(da,kind)
    rh,rr,ra=[np.ptp(v,axis=0)for v in [sh,sr,sa]]
    deltas=rr-rh;fixed_change=sr[0]-sh[0]
    coarse=[0,2,6,8];thinned=np.ptp(sr[coarse],axis=0)-np.ptp(sh[coarse],axis=0)
    material[kind+'_H_range_MPa']=rh;material[kind+'_R_range_MPa']=rr;material[kind+'_operation_range_MPa']=ra
    material[kind+'_angle_deg']=angles;material[kind+'_id']=np.array(names,dtype=str);material[kind+'_location']=np.array(sub)
    def make_summary(group,select,mask_a):
        h=np.where(select[:,None]&mask_a[None,:],rh,-np.inf)
        r=np.where(select[:,None]&mask_a[None,:],rr,-np.inf)
        i=np.unravel_index(np.argmax(h),h.shape);k=np.unravel_index(np.argmax(r),r.shape)
        f=select[:,None]&mask_a[None,:]
        g=np.unravel_index(np.argmax(np.where(f,abs(deltas),-np.inf)),deltas.shape)
        t=np.unravel_index(np.argmax(np.where(f,ra,-np.inf)),ra.shape)
        def tag(loc):return str(names[loc[0]])+'|'+str(sub[loc[0]])+'|'+str(angles[loc[1]])
        return dict(group=group,keys=int(f.sum()),H_peak_range_MPa=rh[i],R_peak_range_MPa=rr[k],H_amplitude_MPa=.5*rh[i],R_amplitude_MPa=.5*rr[k],
                     signed_peak_change_MPa=rr[k]-rh[i],relative_peak_change=(rr[k]-rh[i])/rh[i],H_location=tag(i),R_location=tag(k),
                     R_at_H_peak_MPa=rr[i],H_at_R_peak_MPa=rh[k],same_material_peak=bool(i==k),same_detail=bool(names[i[0]]==names[k[0]]),
                     max_abs_fixed_change_MPa=abs(deltas[g]),signed_at_max_MPa=deltas[g],largest_change_location=tag(g),
                     largest_increase_MPa=deltas[f].max(),largest_decrease_MPa=deltas[f].min(),p95_absolute_change_MPa=np.quantile(abs(deltas[f]),.95),
                     max_operational_range_MPa=ra[t],operational_location=tag(t),max_offset_MPa=stat(fixed_change[f]),
                     max_sampling_error_MPa=stat((thinned-deltas)[f]),max_H_closure_MPa=stat((sh[-1]-sh[0])[f]),max_R_closure_MPa=stat((sr[-1]-sr[0])[f]))
    all_a=np.ones(len(angles),bool)
    summary.append(make_summary(kind,np.ones(len(names),bool),all_a))
    if kind=='main':
        chosen=np.isin(names,weak)
        summary.append(make_summary('selected',chosen,all_a))
        summary.append(make_summary('retained_main',~chosen,all_a))
    if kind=='weld':summary.append(make_summary('weld_normal',np.ones(len(names),bool),angles==0))
    for name in sorted(set(names)):
        z=make_summary(kind,names==name,all_a)
        byid.append(dict(id=name,zone='weld'if kind=='weld'else forcegroup(name),**z))
write('Rplus_stress',summary);write('Rplus_details',byid)
if smoke:
    assert max(v['max_abs_fixed_change_MPa']for v in summary)==0
    assert all(item['pressure_rms_change_MPa']==0 for item in contact)
    print('PASS Rplus identical-state control. No synthetic control files saved.')
    sys.exit(0)
np.savez_compressed(p/'Rplus_fixed_ranges.npz',**material)
residual=stat((RF[0,masks=='selected']-Y[masks=='selected'])/Y[masks=='selected'])
reference=np.sqrt(np.mean((RF[0]-Y)**2))
res=dict(held_states=len(ia),restored_states=len(ridx),nodes=len(w),n_locked=int(len(keys)),adjust_steps=int(adjust+1),
         lock_steps=int(lock-adjust),weak_force_relative_mismatch=residual,target_check=bool(residual<=.001),
         rms_deviation_from_uniform_N=reference,total_change_main_N=float(np.sum((RF[0]-BF[0])[masks!='side'])),
         total_change_side_N=float(np.sum((RF[0]-BF[0])[masks=='side'])),sector_pressure_RMSE_MPa=contact[0]['sector_addition_error_MPa'],
         realized_change_RMS_MPa=contact[0]['pressure_rms_change_MPa'],pressure_change_outside_fraction=contact[0]['outside_weak_share_abs'],
         parent='kkAB Step7 increment 4',probe_inputs_byte_equal=True,scope='One held arm vs one ideal simultaneous adjustment. No replacement, service count, torque sequence, or physical validation.')
(p/'restoration_check.json').write_text(json.dumps(res,indent=2),encoding='utf8')
print('PASS outputs',res)
