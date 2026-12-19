from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
o=Path(__file__).resolve().parent;p=o/'kk_pair'
g=pd.read_csv(o/'patch_geometry.csv'); w=g.tributary_area_mm2.to_numpy();w=w/w.sum()
def rms(a):
    v=a*a if a.ndim==1 else np.sum(a*a,axis=-1)
    return float(np.sqrt(w@v))
def halfstep(z):
    assert np.all(z==z.astype(np.float32).astype(float))

    return .5*np.spacing(np.abs(z.astype(np.float32))).astype(float)
def read(name):
    t=pd.read_csv(p/(name+'_frames.csv'))
    assert len(t)==32 and t.step.iloc[15]=='HIST_03' and t.step.iloc[23]=='TEST1_06' and t.step.iloc[31]=='TEST2_09'
    r=np.load(p/(name+'_fields.npz'));return {k:r[k]for k in ['beam','contact','weld']}
def strength(u,group):
    if group=='weld':
        ang=np.deg2rad(np.arange(-60.,60.001,2.5))
        a=u['weld']
        return a[:,:,0,None]*np.cos(ang)**2+a[:,:,1,None]*np.sin(ang)**2+2*a[:,:,2,None]*np.sin(ang)*np.cos(ang)
    rad=21.653 if group=='main'else 12.095
    mask=pd.read_csv(p/'source_beam_keys.csv').bolt_id.str.startswith(group).to_numpy()
    ang=np.deg2rad(np.arange(-180.,180.,2.5))
    a=u['beam'][:,mask,:]
    return a[:,:,0,None]/(np.pi*rad**2)+(a[:,:,3,None]*np.sin(ang)-a[:,:,4,None]*np.cos(ang))/(np.pi*rad**3/4)
def states(d,k):
    return {s:v[k:k+9]for s,v in d.items()}
def compare(left,right,title):
    z=[]
    for s in range(9):
        ca=left['contact'][s];cb=right['contact'][s];ia=left['contact'][0];ib=right['contact'][0]
        fields={}
        for name,idx in [('shear',slice(1,3)),('normal',0)]:
            d=(ca[:,idx]-ia[:,idx])-(cb[:,idx]-ib[:,idx])

            delta=halfstep(ca[:,idx])+halfstep(cb[:,idx])+halfstep(ia[:,idx])+halfstep(ib[:,idx]) if s else np.zeros_like(d)
            fields[name+'_increment_MPa']=rms(d)
            fields[name+'_ideal_binary32_rounding_envelope_MPa']=rms(delta)
            fields[name+'_absolute_MPa']=rms(ca[:,idx]-cb[:,idx])
        z.append(dict(comparison=title,sample=s,**fields))
    points=[]
    for group in ['main','side','weld']:
        u=strength(left,group);v=strength(right,group)
        dr=np.ptp(u,axis=0)-np.ptp(v,axis=0)
        points.append(dict(comparison=title,group=group,max_abs_MPa=np.max(abs(dr)),RMS_MPa=np.sqrt(np.mean(dr*dr)),p95_abs_MPa=np.quantile(abs(dr),.95)))
    return z,points
A=read('kkAB')
cases=[('AB_c1_vs_c2',states(A,15),states(A,23))]
if '--ab-only'not in sys.argv:
    B=read('kkBA')
    cases+=[('BA_c1_vs_c2',states(B,15),states(B,23)),('AB_vs_BA_c1',states(A,15),states(B,15)),('AB_vs_BA_c2',states(A,23),states(B,23))]
rows=[];points=[]
for label,x,y in cases:
    one,two=compare(x,y,label);rows+=one;points+=two
r=pd.DataFrame(rows);t=pd.DataFrame(points)
print(r.groupby('comparison')[['shear_increment_MPa','shear_ideal_binary32_rounding_envelope_MPa','normal_increment_MPa','normal_ideal_binary32_rounding_envelope_MPa']].max().to_string())
print(t[['comparison','group','max_abs_MPa','RMS_MPa']].to_string(index=False))
if '--ab-only'not in sys.argv:
    r.to_csv(p/'within_between.csv',index=False,encoding='utf-8-sig')
    t.to_csv(p/'within_between_ranges.csv',index=False,encoding='utf-8-sig')
