from pathlib import Path
import sys,math,json,hashlib
import numpy as np
from phase_window import coeff
from range_enclosure import bound
from phase import htimes
from response import rows
from recover import table,digest
eps=2.e-11
rules=('stored','rounded')
fieldpairs=[('W225','U'),('W225','W225'),('L0','H0'),('L1','H1'),('L0','L0'),('L1','L1')]
def interval(c,idx,x,half,law):
    a=bound(c[0],idx,x,half,law,c[1])
    if len(a)==1:a=np.repeat(a,2,axis=0)
    assert a.shape==(2,2,len(x)) and np.all(a>=0.)
    a[:,0]*=1.-eps
    a[:,1]*=1.+eps
    a[1,0]=np.minimum(a[1,0],a[0,0])
    a[1,1]=np.maximum(a[1,1],a[0,1])
    assert np.all(a[:,1]>=a[:,0])
    return a
def rate_arrays(c,idx,x,h,law):
    y=np.empty((2,2,len(idx)))
    for k in range(0,len(idx),3000):
        L=slice(k,k+3000)
        y[:,:,L]=interval(c,idx[L],x[L],h,law)
    return y
def components(inp,name):
    records=dict(np.load(inp/'histories'/(name+'.npz')))
    return [coeff(records,channel,True)for channel in ['main','side','DNV']]
def peaks(c,law,width=.625,steps=10,individual=True):
    count=c[0][0].shape[1]
    n=count if individual else 1
    bins=round(180/width)
    idx=np.repeat(np.arange(count),bins)
    angles=np.tile(np.arange(bins)*2*width+width-180,count)
    lower=np.zeros((2,n))
    prev=np.full_like(lower,np.inf)
    for i in range(steps+1):
        q=rate_arrays(c,idx,angles,width,law)
        upper=lower.copy()
        group=idx if individual else np.zeros_like(idx)
        for j in range(2):
            np.maximum.at(lower[j],group,q[j,0])
            np.maximum.at(upper[j],group,q[j,1])
        assert np.all(upper>=lower)
        prev=np.minimum(prev,upper)
        assert np.all(lower<=prev)
        keep=(q[:,1]>=lower[:,group]).any(axis=0)
        if i==steps or not keep.any():break
        width*=.5
        idx=np.repeat(idx[keep],2)
        angles=(angles[keep,None]+np.array([-width,width])).ravel()
    return np.stack([lower,prev],axis=1)
def atlas(inp,key,root,step=.25,sites=None):
    root.mkdir(exist_ok=True,parents=True)
    cfg=inp/'intervention/kk_pair/sn/curves.json'
    laws=json.loads(cfg.read_bytes())
    stations=np.arange(240) if sites is None else np.array(sites,dtype=int)
    suffix='' if sites is None else '_selected'
    tag=key+str(int(round(1.e6*step)))+suffix
    record=root/(tag+'.json')
    dest=root/(tag+'.npz')
    files=[inp/'histories'/(key+'.npz'),cfg]+[Path(__file__).parent/(file+'.py')for file in ['continuous_atlas','phase_window','range_enclosure','recover']]
    token='|'.join([digest(p)for p in files]+[str(np.__version__),str(step),json.dumps(stations.tolist())])
    signature=hashlib.sha256(token.encode()).hexdigest()
    if record.is_file() and dest.is_file():
        r=json.loads(record.read_bytes())
        if r['signature']==signature and digest(dest)==r['digest']:
            return dict(np.load(dest))
    main,side,toe=components(inp,key)
    bins=round(360./step)
    assert bins%144==0 and abs(step*bins-360)<1.e-12
    ang=np.arange(bins)*step-180.
    values=np.empty((2,2,len(stations),bins))
    for i,k in enumerate(stations):
        values[:,:,i]=rate_arrays(main,np.full(bins,k),ang,step*.5,laws['main_W3'])
    blob=dict(field=values,stations=stations)
    if sites is None:
        blob['peak']=peaks(main,laws['main_W3'],steps=12)
        assert np.all(values.max(-1)[:,1]>=blob['peak'][:,0])
        blob['other']=peaks(side,laws['side_W3'],steps=9,individual=False)
        idx=np.arange(toe[0][0].shape[1])
        blob['toe']=interval(toe,idx,np.zeros(len(idx)),0.,laws['weld'])
    np.savez(dest,**blob)
    record.write_text(json.dumps(dict(signature=signature,digest=digest(dest))),'utf-8')
    return blob
