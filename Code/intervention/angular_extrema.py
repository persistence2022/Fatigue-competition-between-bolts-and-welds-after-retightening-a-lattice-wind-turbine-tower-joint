from pathlib import Path
import math,itertools,sys
import numpy as np
import pandas as pd
o=Path(__file__).resolve().parent;p=o/'kk_pair'
B=pd.read_csv(p/'kkAB_beam_keys.csv');W=pd.read_csv(p/'kkAB_weld_keys.csv')
weak=set(pd.read_csv(o/'bolt_inputs.csv').query('weak_sector').bolt_id)
jobs=['kkAB','kkBA']+(['kkRplus'] if (p/'kkRplus_fields.npz').exists() else [])
out=[]
for name in jobs:
    frames=pd.read_csv(p/(name+'_frames.csv'))
    f=np.load(p/(name+'_fields.npz'))
    home=frames[(frames.step==('LOCK' if name=='kkRplus' else 'HIST_03'))&(frames.time==1)].index[0]
    for cy in range(1,2 if name=='kkRplus' else 3):
        h=home+(cy-1)*8
        assert frames.step[h+8].startswith('TEST'+str(cy))
        for k in ['main','side','weld']:
            if k!='weld':
                mask=B.bolt_id.str.startswith(k);ids=B[mask].bolt_id.to_numpy()
                r=21.653 if k=='main' else 12.095
                a=f['beam'][h:h+9,mask,:]

                t=a[:,:,0]/(np.pi*r*r);x=-a[:,:,4]/(np.pi*r**3/4);y=a[:,:,3]/(np.pi*r**3/4)
                angle=np.deg2rad(np.arange(-180,180,2.5))
            else:
                a=f['weld'][h:h+9]
                t=(a[:,:,0]+a[:,:,1])/2;x=(a[:,:,0]-a[:,:,1])/2;y=a[:,:,2]
                ids=W.hotspot.to_numpy();angle=np.deg2rad(2*np.arange(-60.,60.001,2.5))
            val=t[:,:,None]+x[:,:,None]*np.cos(angle)+y[:,:,None]*np.sin(angle)
            sample=np.max(np.ptp(val,axis=0),axis=1)
            exact=np.zeros(len(ids))
            for i,j in itertools.permutations(range(9),2):
                dt=t[i]-t[j];dx=x[i]-x[j];dy=y[i]-y[j]
                if k!='weld':theta=np.arctan2(dy,dx)
                else:theta=np.clip(np.arctan2(dy,dx),-2*np.pi/3,2*np.pi/3)
                v=dt+dx*np.cos(theta)+dy*np.sin(theta)
                exact=np.maximum(exact,v)
            assert np.all(exact+1e-11>=sample)
            groups={k:np.ones(len(ids),bool)}
            if k=='main':groups.update(selected=np.isin(ids,list(weak)),retained_main=~np.isin(ids,list(weak)))
            for g,use in groups.items():
                one=sample[use];two=exact[use]
                out.append(dict(case=name,cycle=cy,group=g,sites=int(use.sum()),sampled_peak_MPa=one.max(),continuous_peak_MPa=two.max(),
                                peak_gap_MPa=two.max()-one.max(),peak_gap_percent=100*(two.max()-one.max())/two.max(),
                                largest_site_gap_MPa=np.max(two-one)))
df=pd.DataFrame(out)
df.to_csv(p/'angular_check.csv',index=False,encoding='utf-8-sig',float_format='%.17g')
print(df.to_string(index=False))
