from pathlib import Path
import json,sys,hashlib
import numpy as np
import pandas as pd
o=Path(__file__).resolve().parent
p=o/'kk_pair'
protocol=json.loads((o/'kk_protocol.json').read_text('utf8'))
geo=pd.read_csv(o/'patch_geometry.csv')
w=geo.tributary_area_mm2.to_numpy();area=w.sum();w=w/area
bk=pd.read_csv(p/'source_beam_keys.csv');wk=pd.read_csv(p/'source_weld_keys.csv')
src=np.load(p/'source_fields.npz')
ys=np.load(o/'pressure_inputs.npz');kn=ys['Henvq'];pp=ys['HenvP']
drive=(ys['Hshear5']-ys['Hshear-5'])/10.
beta=np.linalg.norm(drive,axis=1)
axis=drive/np.maximum(beta[:,None],1e-14)
t0=np.sum(ys['Hshear0']*axis,axis=1)
assert np.sum(beta<=1e-14)==0 or np.all(axis[beta<=1.e-14]==0)
def rms(x):
    assert len(x)==len(w)
    return np.sqrt(w@(x*x if x.ndim==1 else np.sum(x*x,axis=1)))
def write(f,data):
    pd.DataFrame(data).to_csv(p/(f+'.csv'),encoding='utf-8-sig',index=False,float_format='%.17g')
def pressure(q):
    k=np.clip(np.searchsorted(kn,q),1,len(kn)-1)
    a=(q-kn[k-1])/(kn[k]-kn[k-1]);return pp[k-1]+a*(pp[k]-pp[k-1])
def increment(t,last,q):
    inner=kn[(kn>min(q,last))&(kn<max(q,last))]
    for r in np.r_[inner if q>last else inner[::-1],q]:
        cap=.3*pressure(r)
        t=np.clip(t+beta*(r-last),-cap,cap)
        last=r
    return t
def model_state(seq):
    x=t0.copy();last=0.
    for q in seq:
        x=increment(x,last,q);last=q
    return x
def matched(seq):
    s=np.array([model_state(protocol['histories'][k])for k in ['AB','BA']])
    last=0.
    out=[]
    for q in seq:
        s=increment(s,last,q)
        out.append(s.copy());last=q
    return np.array(out)
def paths(arm):
    return json.loads((p/('kk'+arm+'_path.json')).read_text('utf8'))
a=paths('AB');b=paths('BA')
assert a[3:]==b[3:]
def nominal(steps):
    result=[]
    for st in steps:
        x=np.linspace(st['q_start'],st['q_end'],st['nominal_increments']+1)[1:]
        result.extend(x)
    return result
Q=[0.]+nominal(a[3:])
assert len(Q)==17 and np.allclose(Q[:9],Q[8:])
z=matched(Q)
pre=[]
for cycle in [1,2]:
    h=(cycle-1)*8
    for j in range(9):
        A,B=z[h+j]
        pre.append(dict(cycle=cycle,sample=j,q=Q[h+j],absolute_rms_MPa=rms(A-B),increment_rms_MPa=rms((A-z[h,0])-(B-z[h,1]))))
write('kk_model_short',pre)
if '--model-only'in sys.argv:
    print('Frozen matched-path prediction',pd.DataFrame(pre).groupby('cycle').max().to_dict())
    sys.exit(0)
smoke='--smoke'in sys.argv
def load_branch(k):
    name='kk'+k
    sched=paths(k)
    if smoke:
        rec=[]
        for step in sched:
            for j in range(1,step['nominal_increments']+1):
                rec.append(dict(step=step['step'],frame=j,time=j/step['nominal_increments']))
        f=pd.DataFrame(rec)
        field={key:np.repeat(src[key],len(f),axis=0)for key in ['beam','contact','weld']}
    else:
        f=pd.read_csv(p/(name+'_frames.csv'))
        for kind in ['beam','weld']:
            assert (p/(name+'_'+kind+'_keys.csv')).read_bytes()==(p/('source_'+kind+'_keys.csv')).read_bytes()
        d=np.load(p/(name+'_fields.npz'));assert np.array_equal(d['node_ids'],geo.node)
        field={key:d[key] for key in ['beam','contact','weld']}
        assert np.isfinite(field['contact'][:,:,[0,1,2,6,7,8,9,10,11]]).all()
        assert np.isfinite(field['weld']).all() and np.isfinite(field['beam']).all()
    f['leg']=f.step.map({e['step']:e['leg'] for e in sched})
    assert np.isfinite(f.leg).all()
    f['q']=[sched[g-1]['q_start']+(sched[g-1]['q_end']-sched[g-1]['q_start'])*t for g,t in zip(f.leg,f.time)]
    f['sample']=f.groupby('step',sort=False).cumcount()+1
    assert np.allclose(f.groupby('step').time.max(),1,atol=1e-10)
    f['origin']=f.index
    return f,field
fa,X=load_branch('AB');fb,Y=load_branch('BA')
assert len(fa) and len(fb)
def check_pair(f):
    t=f[(f.leg>3)|((f.leg==3)&(abs(f.time-1)<1e-9))].copy()
    t['tick']=np.round(t.time,8)
    return t
common=check_pair(fa).merge(check_pair(fb),how='inner',on=['leg','tick'],validate='one_to_one',suffixes=('_A','_B')).sort_values(['leg','tick'])
assert np.allclose(common.q_A,common.q_B,atol=1e-9,rtol=0)
assert all((common[common.leg==j].tick==1).sum()==1 for j in range(3,10))
assert len(common)==len(check_pair(fa))==len(check_pair(fb)), 'Nonmatching convergence grids require explicit evaluation'
q=common.q_A.to_numpy(); model=matched(q)
aa=common.origin_A.to_numpy();bb=common.origin_B.to_numpy()
Ax=X['beam'][aa];Bx=Y['beam'][bb]
Ac=X['contact'][aa];Bc=Y['contact'][bb]
Aw=X['weld'][aa];Bw=Y['weld'][bb]

groups={k:sub.index.to_numpy() for k,sub in bk.groupby('bolt_id')}
assert len(groups)==96 and all(len(inds)==10 for inds in groups.values())
axial_span=max(np.ptp(v[:,indices,0],axis=1).max()for indices in groups.values()for v in [Ax,Bx])

f0=p/'section_keys.csv'
ref=pd.read_csv(f0)
key=['instance','element','integration_point','bolt_id']
ix=bk.set_index(key).index.get_indexer(ref.set_index(key).index)
assert (ix>=0).all() and len(ix)==96 and len(np.unique(ix))==96
reference=pd.read_csv(o/'bolt_inputs.csv').set_index('bolt_id').loc[ref.bolt_id]
assert np.max(abs(src['beam'][0,ix,0]-reference.H_axial_N.to_numpy()))<1e-6
masks={'main':ref.bolt_id.str.startswith('main').to_numpy(),'side':ref.bolt_id.str.startswith('side').to_numpy()}
radii={'main':21.653,'side':12.095}
def stresstrace(k,t):
    if k=='weld':
        a=np.deg2rad(np.arange(-60.,60.001,2.5))
        return t[:,:,0,None]*np.cos(a)**2+t[:,:,1,None]*np.sin(a)**2+2*t[:,:,2,None]*np.sin(a)*np.cos(a)
    a=np.deg2rad(np.arange(-180.,180.,2.5));r=radii[k]
    A=np.pi*r**2;Z=np.pi*r**3/4
    return t[:,:,0,None]/A+t[:,:,3,None]*np.sin(a)/Z-t[:,:,4,None]*np.cos(a)/Z
def project(t):
    return np.sum(t[:,1:3]*axis,axis=1)
curves=[];summary=[];terminal=[];points=[];sampling=[];spatial=[]
for cycle in [1,2]:
    idx=np.where((common.leg.to_numpy()>=4+3*(cycle-1)) & (common.leg.to_numpy()<=6+3*(cycle-1)))[0]
    idx=np.r_[idx[0]-1,idx]
    home=idx[0];assert abs(q[home])<1e-10 and abs(q[idx[-1]])<1e-10
    local=[]
    for j,ii in enumerate(idx):
        ca,cb=Ac[ii],Bc[ii]; da=ca-Ac[home];db=cb-Bc[home]
        z1,z2=model[ii]
        pred=(z1-model[home,0])-(z2-model[home,1])
        reduced=project(da)-project(db)
        weightmask=np.isfinite(ca[:,3])&np.isfinite(cb[:,3])
        valid=weightmask&np.isfinite(da[:,3])&np.isfinite(db[:,3])
        gap_abs=ca[:,3]-cb[:,3]
        gap_inc=da[:,3]-db[:,3]
        vector=da[:,1:3]-db[:,1:3]
        relP=da[:,0]-db[:,0]; force=da[:,6:9]-db[:,6:9]
        active=(beta>1.e-14)
        row=dict(cycle=cycle,sample=j,q=q[ii],leg=int(common.leg.iloc[ii]),frame_AB=int(common.frame_A.iloc[ii]),frame_BA=int(common.frame_B.iloc[ii]),
                     projected_active_only_rms_MPa=np.sqrt(np.sum(w[active]*reduced[active]**2)/w[active].sum()),
                     projected_direction_coverage=float(w[active].sum()),
                     CPRESS_absolute_rms_MPa=rms(ca[:,0]-cb[:,0]),CPRESS_increment_rms_MPa=rms(relP),CSHEAR_absolute_rms_MPa=rms(ca[:,1:3]-cb[:,1:3]),
                     CSHEAR_increment_rms_MPa=rms(vector),projected_increment_rms_MPa=rms(reduced),model_increment_rms_MPa=rms(pred),paired_model_error_rms_MPa=rms(pred-reduced),
                     shear_field_error_AB_MPa=rms(z1-project(ca)),shear_field_error_BA_MPa=rms(z2-project(cb)),
                     valid_gap_nodes=int(valid.sum()),valid_gap_area_fraction=w[valid].sum(),COPEN_increment_rms_mm=np.sqrt(w[valid]@(gap_inc[valid]**2)/w[valid].sum()),
                     COPEN_absolute_max_mm=abs(gap_abs[weightmask]).max(),pressure_class_changed_area=w[(ca[:,0]>.001)!=(cb[:,0]>.001)].sum(),
                     pressure_positive_area_AB=w[ca[:,0]>.001].sum(),pressure_positive_area_BA=w[cb[:,0]>.001].sum(),
                     CSHEARF_increment_max_N=np.max(np.linalg.norm(force,axis=1)),CSHEARF_increment_resultant_N=np.linalg.norm(force.sum(axis=0)),
                     CPRESS_resultant_AB_N=area*(w@ca[:,0]),CPRESS_resultant_BA_N=area*(w@cb[:,0]))
        for g,mask in masks.items():
            bsel=ix[mask];ab=Ax[ii,bsel,0]-Bx[ii,bsel,0]
            row[g+'_axial_max_N']=np.max(abs(ab))
            row[g+'_axial_rms_N']=np.sqrt(np.mean(ab**2))
            row[g+'_increment_axial_max_N']=np.max(abs(ab-(Ax[home,bsel,0]-Bx[home,bsel,0])))
        local.append(row);curves.append(row)
    best=int(np.argmax([r['CSHEAR_increment_rms_MPa']for r in local]))
    ii=idx[best]
    vx=Ac[ii]-Ac[home];vy=Bc[ii]-Bc[home]
    for k in range(len(geo)):
        spatial.append(dict(cycle=cycle,q=q[ii],sample=best,node=int(geo.node.iloc[k]),x_mm=geo.x.iloc[k],y_mm=geo.y.iloc[k],area_mm2=w[k]*area,
                            shear_increment_difference_MPa=np.linalg.norm(vx[k,1:3]-vy[k,1:3]),pressure_increment_difference_MPa=vx[k,0]-vy[k,0]))
    for st,event in [(home,'start'),(idx[-1],'end')]:
        for id_,loc in enumerate(ix):
            terminal.append(dict(cycle=cycle,event=event,bolt_id=ref.bolt_id.iloc[id_],instance=ref.instance.iloc[id_],element=ref.element.iloc[id_],
                          Step4_N=src['beam'][0,loc,0],AB_N=Ax[st,loc,0],BA_N=Bx[st,loc,0],delta_N=Ax[st,loc,0]-Bx[st,loc,0]))
    for kind in ['main','side','weld']:
        if kind=='weld':keys=wk;u,v=Aw[idx],Bw[idx]
        else:
            filt=bk.bolt_id.str.startswith(kind).to_numpy();keys=bk[filt].reset_index(drop=True)
            u,v=Ax[idx][:,filt],Bx[idx][:,filt]
        su,sv=stresstrace(kind,u),stresstrace(kind,v)
        ra,rb=np.ptp(su,axis=0),np.ptp(sv,axis=0)
        directions=np.arange(-60.,60.001,2.5) if kind=='weld' else np.arange(-180.,180.,2.5)
        delta=ra-rb
        init=su[0]-sv[0]
        inc=(su-su[0])-(sv-sv[0])
        coord=np.unravel_index(np.argmax(abs(delta)),delta.shape)

        turning=np.array([0]+[j for j,ii in enumerate(idx) if j>0 and common.tick.iloc[ii]==1])
        assert len(turning)==4
        sd=np.ptp(su[turning],axis=0)-np.ptp(sv[turning],axis=0)
        location=keys.iloc[coord[0]]
        ident=(str(location.hotspot)+'|'+str(location.station)) if kind=='weld' else (str(location.bolt_id)+'|'+str(location.element))
        summary.append(dict(cycle=cycle,group=kind,keys=int(ra.size),peak_range_AB_MPa=ra.max(),peak_range_BA_MPa=rb.max(),max_abs_range_difference_MPa=np.max(abs(delta)),
                        rms_range_difference_MPa=np.sqrt(np.mean(delta**2)),p95_abs_range_difference_MPa=np.quantile(abs(delta),.95),at_key=ident,angle_deg=directions[coord[1]],
                        AB_at_difference_MPa=ra[coord],BA_at_difference_MPa=rb[coord],max_abs_initial_offset_MPa=abs(init).max(),
                        max_abs_increment_difference_MPa=abs(inc).max(),max_abs_effect_of_thinning_MPa=np.max(abs(delta-sd)),
                        normal_only_range_difference_MPa=np.max(abs(delta[:,directions==0])) if kind=='weld' else np.nan))
        for col in ['AB','BA']:
            F=su if col=='AB'else sv
            sampling.append(dict(cycle=cycle,group=kind,history=col,n_frames=len(idx),n_retained=len(turning),
                    max_abs_thinning_MPa=np.max(np.abs(np.ptp(F,axis=0)-np.ptp(F[turning],axis=0))),max_abs_first_last_MPa=np.max(abs(F[-1]-F[0]))))
        for j in np.arange(len(keys)):
            ii=np.argmax(abs(delta[j]))
            points.append(dict(cycle=cycle,group=kind,identity=keys.iloc[j].hotspot if kind=='weld'else keys.iloc[j].bolt_id,
                         station_or_element=keys.iloc[j].station if kind=='weld'else keys.iloc[j].element,angle_deg=directions[ii],
                         range_AB_MPa=ra[j,ii],range_BA_MPa=rb[j,ii],signed_difference_MPa=delta[j,ii]))
if smoke:
    for r in curves:
        assert r['CSHEAR_increment_rms_MPa']==0 and r['main_axial_max_N']==0
    assert all(r['max_abs_range_difference_MPa']==0 for r in summary)
    print('PASS identical-field in-memory controls, no simulated control fields persisted')
    sys.exit(0)
assert len(terminal)==384 and len(summary)==6 and len(curves)==18
assert max(abs(r['model_increment_rms_MPa']-t['increment_rms_MPa'])for r,t in zip(curves,pre))<1.e-10
write('paired_probe',curves);write('paired_stress',summary);write('terminal_forces',terminal)
write('stress_by_station',points);write('sampling_check',sampling);write('peak_field',spatial)
nref=int(np.sum(beta<=1e-14))
quality=dict(n_common_frames=len(common),n_AB=len(fa),n_BA=len(fb),max_axial_span_N=axial_span,n_patches=len(w),n_bolts=len(groups),
            n_weld_stations=len(wk),n_inactive_projection_axes=nref,projection_area_undefined=float(np.sum(w[beta<=1e-14])),
            archives={f.name:hashlib.sha256(f.read_bytes()).hexdigest()for f in list(p.glob('*_fields.npz'))+[o/'kk_protocol.json',p/'kkAB.inp',p/'kkBA.inp',f0]})
(p/'pair_check.json').write_text(json.dumps(quality,indent=2),encoding='utf8')
print('PASS full-model diagnostic',quality)
