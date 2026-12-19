from pathlib import Path
import pandas as pd
import numpy as np
o=Path(__file__).resolve().parent
geo=pd.read_csv(o/'patch_geometry.csv').set_index('node')
y=np.load(o/'pressure_inputs.npz')
w=geo.tributary_area_mm2.to_numpy();w=w/w.sum()
def rms(x):
    return np.sqrt(np.sum(w*x**2))
measured=np.load(o/'return_shear.npz')['field']
Q=y['Henvq'];P=y['HenvP']
def interp(x):
    k=np.clip(np.searchsorted(Q,x),1,len(Q)-1)
    h=(x-Q[k-1])/(Q[k]-Q[k-1])
    return P[k-1]*(1-h)+P[k]*h
for j,q in enumerate(Q):
    np.testing.assert_allclose(interp(q),P[j],rtol=0.,atol=1e-12)
np.testing.assert_allclose(interp((Q[0]+Q[1])/2),(P[0]+P[1])/2,rtol=0.,atol=1e-10)
beta=(y['Hshear5']-y['Hshear-5'])/10
slope=np.linalg.norm(beta,axis=1)
direction=beta/np.maximum(1e-14,slope[:,None])
origin=np.sum(y['Hshear0']*direction,axis=1)
rows=[]
for model in ('secant','scalar_cap','scalar_cap_observed_pressure','vector_cap','vector_cap_observed_pressure'):
    scalar=not model.startswith('vector')
    z=origin.copy() if scalar else y['Hshear0'].copy()
    last=0.
    for a,b,checkflag in [(0,5,False),(5,-5,False),(-5,5,True)]:
        if checkflag:
            end=y['Hcheckq'][-1]
            qs=np.unique(np.r_[Q[(Q>a)&(Q<end)],y['Hcheckq']])
        else:
            knots=Q[(Q>min(a,b)) & (Q<max(a,b))]
            qs=np.r_[knots if b>a else knots[::-1],b]
        for qq in qs:
            z=z+(slope if scalar else beta)*(qq-last)
            last=qq
            idx=np.flatnonzero(y['Hcheckq']==qq) if checkflag else []
            p0=interp(qq)
            if checkflag and model.endswith('observed_pressure'):
                a0=np.r_[-5,y['Hcheckq']]
                r=np.clip(np.searchsorted(a0,qq),1,len(a0)-1)
                interp0=(qq-a0[r-1])/(a0[r]-a0[r-1])
                p0=(P[0] if r==1 else y['HcheckP'][r-2])*(1-interp0)+y['HcheckP'][r-1]*interp0
            limit=.3*p0
            if model!='secant':
                if scalar: z=np.clip(z,-limit,limit)
                else: z=z*np.minimum(1.,limit/np.maximum(1e-15,np.linalg.norm(z,axis=1)))[:,None]
            if len(idx):
                obs=np.sum(measured[idx[0]]*direction,axis=1)
                pred=z.copy() if scalar else np.sum(z*direction,axis=1)
                difference=pred-obs
                rows.append(dict(method=model,q=qq,projected_field_rms_error_MPa=rms(difference),observed_rms_MPa=rms(obs),predicted_rms_MPa=rms(pred),
                            p95_abs_error_MPa=np.quantile(abs(difference),.95),max_abs_error_MPa=np.max(abs(difference))))
r=pd.DataFrame(rows)
r.to_csv(o/'shear_return_check.csv',index=False,encoding='utf-8-sig')
assert len(r)==55
print(r.groupby('method').projected_field_rms_error_MPa.agg(['min','mean','max']).to_string())
