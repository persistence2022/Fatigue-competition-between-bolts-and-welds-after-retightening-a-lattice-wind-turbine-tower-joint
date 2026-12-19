from pathlib import Path
import numpy as np
import pandas as pd
o=Path(__file__).resolve().parent
w0=pd.read_csv(o/'patch_geometry.csv')
b=pd.read_csv(o/'normal_transfer.csv')
a=pd.read_csv(o/'probe_summary.csv')
y=np.load(o/'pressure_inputs.npz')
w=w0.tributary_area_mm2.to_numpy()
w=w/w.sum()
def rms(v): return np.sqrt(np.sum(w*v**2))
Q=y['Henvq'];P=y['HenvP'];j=np.where(Q==0)[0][0]
add=np.zeros(len(w))
for r in b.itertuples():
    mask=(w0.nearest_main==r.bolt).to_numpy()
    add[mask]=P[j,mask]*r.added_normal_N/r.pre_normal_N
s=(y['Hshear5']-y['Hshear-5'])/10
k=np.linalg.norm(s,axis=1);t0=np.sum(y['Hshear0']*s,axis=1)/np.maximum(1e-14,k)
def path(qs):
    for l,r in zip(qs,qs[1:]):
        tmp=Q[(Q>min(l,r))&(Q<max(l,r))]
        last=l
        for q in np.r_[tmp if l<r else tmp[::-1],r]:
            i=np.clip(np.searchsorted(Q,q),1,len(Q)-1)
            t=(q-Q[i-1])/(Q[i]-Q[i-1])
            yield k*(q-last),P[i-1]*(1-t)+P[i]*t
            last=q
def advance(t,increment,p):
    return np.clip(t+increment,-.3*p,.3*p)
rows=[]
for order in [1,-1]:
    t=t0.copy()
    for du,p in path([0,order*5,-order*5,0]):t=advance(t,du,p)
    for amplitude in [.5,3.]:
        signal=a[(a.arm=='Rplus')&(a.amplitude==amplitude)&(a.cycle==1)].iloc[0].peak_increment_rms_MPa
        for frac in [-.01,-.005,-.001,.001,.005,.01]:
            x=advance(t,0,P[j]+add)
            z=advance(t,0,P[j]+add*(1+frac))
            x0=x.copy();z0=z.copy();peak=0
            for du,p in path([0.,amplitude,-amplitude,0.]):
                x=advance(x,du,p+add)
                z=advance(z,du,p+add*(1+frac))
                peak=max(peak,rms((x-x0)-(z-z0)))
                assert (abs(x-z)<=.3*abs(frac)*add+1e-11).all()

            assert np.max(abs(x0-z0))<1e-12
            bound=.3*abs(frac)*rms(add)
            assert peak<bound+1e-10
            rows.append(dict(history='AB' if order==1 else 'BA',amplitude=amplitude,relative_added_force_mismatch=frac,
                    peak_increment_rms_MPa=peak,upper_bound_MPa=bound,nominal_history_signal_MPa=signal,
                    sufficient_max_relative_mismatch=signal/(.3*rms(add)),max_mismatch_per_bolt_N=abs(frac)*b.added_normal_N.max()))
r=pd.DataFrame(rows);r.to_csv(o/'mismatch.csv',encoding='utf-8-sig',index=False)
print(r.groupby('amplitude')[['peak_increment_rms_MPa','upper_bound_MPa','sufficient_max_relative_mismatch']].max().to_string())
