from pathlib import Path
import numpy as np
import json,sys,itertools
from exclusion import bounds,levels
from phase_window import coeff
from phase import htimes
from response import rows
from recover import table

pad=4.e-10
def centres(q):
    return np.arange(q,dtype=float)*360./q-180.
def channel(a,key):
    return a[key.split('_')[0]]
def axes(a,key):
    c=channel(a,key)
    count=c[0][0].shape[1]
    indices=np.arange(count)
    if key.endswith('_normal'):return indices,np.zeros(count),0.
    span=180. if key.startswith('side')else 60.
    n=round(span/1.25)
    return np.repeat(indices,n),np.tile(np.arange(n)*2.5+1.25-span,count),1.25
def bisect(I,t,h,s):
    return np.repeat(I[s],2),(t[s,None]+np.array([-.5*h,.5*h])).ravel(),.5*h

def maximum(a,key,curve,depth):
    c=channel(a,key)
    if key.startswith('main'):
        p,q,z=levels(c,curve,depth)
        return np.stack([p,q])
    I,t,h=axes(a,key)
    l,u=0.,np.inf
    for k in range(depth+1):
        low,high=bounds(c,I,t,h,curve)
        l=max(l,low.max())
        u=min(u,high.max())
        assert l<=u
        live=high>l
        if h==0. or u<=l*(1.+2.e-8) or k==depth or not live.any() or live.sum()>100000:break
        I,t,h=bisect(I,t,h,live)
    return np.array([l,u])
def domain(inp):
    cfg=json.loads((inp/'competition/config.json').read_bytes())
    laws=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())
    curves={k:v for k,v in laws.items() if k.startswith(('main_','side_'))}
    assert set(curves)=={z+'_'+w for z in ['main','side']for w in cfg['choices']}
    curves.update({k:laws['weld']for k in cfg['welds']})
    parts={}
    for name in cfg['old']:
        rec=dict(np.load(inp/'histories'/(name+'.npz')))
        parts[name]={k:coeff(rec,k,True)for k in ('main','side','DNV','IIW')}
    return cfg,curves,parts

def generate(inp,dest,depth):
    dest.mkdir(exist_ok=True,parents=True)
    cfg,curves,parts=domain(inp)
    per=[]
    for field in cfg['old']:
        for k,cv in curves.items():
            t=maximum(parts[field],k,cv,depth).reshape(2,-1)
            per.extend(dict(field=field,channel=k,index=i+1,lo=p,hi=q)for i,(p,q)in enumerate(t.T))
        print(field,len(per),flush=True)
        table(dest/'material_maxima.csv',per)
    assert len(per)==len(cfg['old'])*(240*len(cfg['choices'])+len(cfg['choices'])+len(cfg['welds']))
def values(records):
    d={}
    for r in records:
        c=d.setdefault((r['field'],r['channel']),[])
        assert len(c)+1==int(r['index'])
        c.append((float(r['lo']),float(r['hi'])))
    return {k:np.array(v).T.squeeze() for k,v in d.items()}
if __name__=='__main__':generate(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 12)
