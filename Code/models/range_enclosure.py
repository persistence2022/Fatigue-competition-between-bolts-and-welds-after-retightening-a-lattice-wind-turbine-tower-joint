from pathlib import Path
import numpy as np
import itertools,sys,math,json
from recover import table,cycles,stress
from probe_fields import paired
from paths import section_labels

def half_ranges(y):
    nt,m=y.shape
    stack=np.empty_like(y);stack[0]=y[0]
    h=np.zeros(m,dtype=np.int32)
    r=np.zeros((nt-1,m));count=np.zeros(m,dtype=np.int32)
    def emit(ids,v):
        if not len(ids):return
        r[count[ids],ids]=v
        count[ids]+=1
    def push(j,row):
        h[j]+=1
        stack[h[j],j]=row[j]
        while j.size:
            j=j[h[j]>=2]
            if not j.size:break
            k=h[j]
            first=stack[k-2,j];middle=stack[k-1,j];last=stack[k,j]
            old=abs(first-middle)
            keep=old<=abs(middle-last)
            j=j[keep]
            if not j.size:break
            atStart=k[keep]==2
            emit(j,old[keep])
            emit(j[~atStart],old[keep][~atStart])
            stack[0,j[atStart]]=middle[keep][atStart]
            h[j]-=np.where(atStart,1,2).astype('i4')
            stack[h[j],j]=last[keep]
    d=np.sign(y[1]-y[0])
    for i in range(1,nt-1):
        v=np.sign(y[i+1]-y[i]);v=np.where(v==0,d,v)
        push(np.flatnonzero(d*v<0),y[i]);d=v
    push(np.flatnonzero(d!=0),y[-1])
    for i in range(1,h.max()+1):
        j=np.flatnonzero(h>=i)
        emit(j,abs(stack[i,j]-stack[i-1,j]))
    assert np.all(count<=nt-1)
    return r

def increment(r,curve):
    t=curve['lower_range_MPa'][0];a,b=curve['log10A']
    return np.where(r>=t,r**3*10.**(-a),r**5*10.**(-b))
def enclosure(y,E,curve):
    assert curve['slopes']==[3,5] and curve['cutoff_MPa']==0.
    t=curve['lower_range_MPa'][0];a,b=curve['log10A']
    factors=[t**3*10.**(-a),t**5*10.**(-b)]
    ranges=half_ranges(y)
    active=(ranges>0).any(axis=1)
    nzero=len(ranges)-active.sum()
    r=ranges[active];values=[]
    for err in E:
        left=np.maximum(0.,r-err);right=r+err
        crosses=(left<t)&(right>=t)
        f=increment(left,curve);g=increment(right,curve)
        low=np.where(crosses,np.minimum(f,min(factors)),f)
        high=np.where(crosses,np.maximum(g,max(factors)),g)
        extra=np.where(err>=t,np.maximum(increment(err,curve),max(factors)),increment(err,curve))
        values.append(np.array([.5*low.sum(0)*(1.-5.e-13),.5*(high.sum(0)+nzero*extra)*(1.+5.e-13)]))
    return np.stack(values)
def coefficients(a,pop,thick):
    x,y,z=np.moveaxis(a,-1,0)
    if pop=='DNV':
        t=np.maximum(1.,thick/25.)**.2
        return (x+y)*.5*t,z*t,(x-y)*.5*t,2
    r=21.653 if pop=='main'else 12.095
    return x/(np.pi*r*r),y/(np.pi*r**3/4.),-z/(np.pi*r**3/4.),1
def quantization(a,pop):
    if pop=='DNV':return np.zeros(a.shape[:2])
    assert np.array_equal(a.astype('f4'),a)
    x,y,z=np.moveaxis(abs(np.spacing(a.astype('f4')).astype(float))*.5,-1,0)
    r=21.653 if pop=='main'else 12.095
    return x/(np.pi*r*r)+np.hypot(y,z)/(np.pi*r**3/4.)
def periodic_series(y):
    a=np.argmax(y,axis=0)
    i=(a[None,:]+np.arange(len(y)+1)[:,None])%len(y)
    return np.take_along_axis(y,i,axis=0)
def bound(c,sta,az,half,curve,err,closed=False,state_error=0.):
    a,b,d,k=c
    t=k*np.deg2rad(az)
    s=np.sin(t);r=np.cos(t)
    x=a[:,sta]+b[:,sta]*s+d[:,sta]*r
    h=half*k*np.pi/180.
    di=np.ptp(b[:,sta]*r-d[:,sta]*s,axis=0)
    sec=np.hypot(np.ptp(b,axis=0),np.ptp(d,axis=0))[sta]
    tol=(h*di+.5*h*h*sec)+1.e-9+2.*state_error
    if closed:x=periodic_series(x)
    if err is None:return enclosure(x,[tol],curve)
    pad=err[:,sta]
    limits=enclosure(x,[tol,tol+2.*pad.max(0)],curve)
    if closed or half>.025:return limits
    dy=np.diff(x,axis=0)
    flip=dy[1:]*dy[:-1]<0
    take=(flip.sum(0)==1)&(abs(dy)>tol+pad[1:]+pad[:-1]).all(axis=0)
    pos=np.flatnonzero(take)
    if not len(pos):return limits
    t=flip[:,pos].argmax(0)+1
    for seg in [0,1]:
        inf=[];sup=[]
        for j in [0,-1]:
            e=tol[pos]+seg*(pad[j,pos]+pad[t,pos])
            w=abs(x[j,pos]-x[t,pos])
            inf.append(w-e);sup.append(w+e)
        OK=np.min(inf,axis=0)>curve['lower_range_MPa'][0]
        den=.5*10.**(-curve['log10A'][0])
        limits[seg,0,pos[OK]]=den*(np.array(inf)[:,OK]**3).sum(0)*(1.-5.e-13)
        limits[seg,1,pos[OK]]=den*(np.array(sup)[:,OK]**3).sum(0)*(1.+5.e-13)
    return limits
def combine(V,pop,rounded=True):
    name='DNV' if pop=='DNV' else 'beam'
    def part(t):
        if name=='DNV':return t[name]
        return t[name][:,:240] if pop=='main' else t[name][:,240:]
    p,h,a,r=map(part,V)
    b=np.concatenate((h[0:1],a,r[1:]))
    assert np.array_equal(a[-1],r[0])
    th=V[0]['DNV_thickness'] if pop=='DNV' else None
    return [coefficients(x,pop,th)for x in (p,h,b,r)],(quantization(p,pop) if rounded else np.zeros(p.shape[:2]))

def objectives(P,H,B,U,age):
    p,h,b,u=P[1],H[1],B[1],U[1]
    q,k,c,v=P[0],H[0],B[0],U[0]
    one=np.ones_like(p)
    tests=[('prior',-1,one/p,one/q),('Hend',-1,(one-h)/p,(one-k)/q),('Rend',-1,(one-b)/p,(one-c)/q)]
    for n in age:
        tests.append(('H',n,np.maximum(0.,one-n*p)/h,np.maximum(0.,one-n*q)/k))
        l=one-b-n*p;z=one-c-n*q
        tests.append(('R',n,np.where(l<=0,0.,1.+l/u),np.where(z<=0,0.,1.+z/v)))
    return tests

def search(base,tag,groups,depth=17,trace=None,closed=False,extra=None,alternative=None,state_error=0.,fault=None,resistance='W3'):
    curves=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    V,labels=paired(base,tag)
    if alternative is not None:V[0]=alternative
    if fault is not None:fault(V,labels)
    labels=section_labels(base,labels)
    out=[]
    for channel in groups:
        pop='DNV' if channel in ['sector','normal'] else ('side' if channel=='side' else 'main')
        samples,errors=combine(V,pop,alternative is None)
        curve=curves[pop+'_'+resistance if pop!='DNV'else'weld']
        keys=labels[pop]
        if pop=='main':
            start=np.arange(30,40) if channel=='04' else np.r_[0:30,40:240]
        else:start=np.arange(len(keys))
        if channel=='normal':
            grid=np.zeros(1);half=0.
        elif channel=='sector':
            grid=np.arange(-58.75,60,2.5);half=1.25
        else:
            grid=np.arange(-178.75,180,2.5);half=1.25
        cells=np.repeat(start,len(grid));az=np.tile(grid,len(start))
        age=[0,43500,44000,44519,44520,44521,44522,44523,44524]
        if closed:age=[0,43500,43968,43969,43970,43971,43972,43973,43974,44000]
        if extra is not None:age=extra
        variables=[(key,n)for key,n,*_ in objectives(*[np.ones((2,1))for i in range(4)],age)]
        tol=['fixed','quantized'] if pop!='DNV' and alternative is None else ['fixed']
        hi=np.full((len(tol),len(variables)),np.inf);lo=hi.copy()
        witness={};steps=0
        for level in range(depth+1):
            dim=len(cells);steps+=dim
            mask=np.zeros(dim,dtype=bool)
            local=np.full_like(lo,np.inf)
            for k in range(0,dim,6500):
                sub=slice(k,min(dim,k+6500))
                sta=cells[sub];u=az[sub]
                prior,h,b,r=(bound(mat,sta,u,half,curve,errors if i==0 and pop!='DNV'else None,closed and i==0,0. if i==0 else state_error)for i,mat in enumerate(samples))
                for v in range(len(tol)):
                    with np.errstate(divide='ignore',invalid='raise'):
                        values=objectives(prior[v],h[0],b[0],r[0],age)
                    for j,(key,n,a,c) in enumerate(values):
                        assert np.all(a<=c)
                        q=c.argmin()
                        if c[q]<hi[v,j]:
                            hi[v,j]=c[q]
                            witness[v,j]=(keys[sta[q]],u[q])
                        z=a.argmin();local[v,j]=min(local[v,j],a[z])
                        if hi[v,j]>0. and np.isfinite(hi[v,j]):mask[sub]|=(a<=hi[v,j])
                        elif not np.isfinite(hi[v,j]):mask[sub]|=np.isfinite(a)
            lo=np.minimum(local,hi)
            if trace is not None:
                trace.append(dict(case=tag,group=channel,level=level,cells=dim,half=half,split=mask.sum(),priorLo=lo[0,0],priorHi=hi[0,0],endLo=lo[0,2],endHi=hi[0,2]))
            if level==depth or not mask.any() or half==0:break
            half*=.5;cells=np.repeat(cells[mask],2);az=(az[mask,None]+np.array([-half,half])).ravel()
        assert np.all(np.isfinite(hi)) and np.all(np.isfinite(lo))
        for v,md in enumerate(tol):
            for j,(key,n) in enumerate(variables):
                point,z=witness[v,j]
                out.append(dict(case=("closed" if closed else tag),group=channel,mode=md,key=key,n=n,low=math.nextafter(lo[v,j],-np.inf) if lo[v,j]>0 else 0.,high=math.nextafter(hi[v,j],np.inf)if hi[v,j]>0 else 0.,sample=point,angle=z,cellRadius=half,evaluated=steps))
        print(tag,channel,steps,lo[0,:3],hi[0,:3],flush=True)
    return out
def joint_bounds(results,modes=('fixed','quantized')):
    collected=[]
    for view in ['normal','sector']:
        for mode in modes:
            a=[r for r in results if r['group'] in ['04','other','side',view]and r['mode']==('fixed' if r['group']==view else mode)]
            def get(key,n,prop='low',fresh=False):
                pool=[r for r in a if r['key']==key and r['n']==(0 if fresh and r['group']=='04' else n)]
                assert len(pool)==4
                return min(pool,key=lambda z:z[prop])[prop]
            def pair(key,n,fresh=False):
                return tuple(get(key,n,p,fresh)for p in ('low','high'))
            prior=pair('prior',-1)
            for n in sorted({r['n'] for r in a if r['n']>=0}):
                row=dict(case=a[0]['case'],view=view,mode=mode,n=n,priorLo=prior[0],priorHi=prior[1])
                for key in ['H','R']:
                    x=pair(key+'end',-1);row[key+'endLo']=x[0];row[key+'endHi']=x[1]
                for arm in 'HRVC':
                    x,y=pair('H' if arm in 'HV'else 'R',n,arm in 'VC')
                    row[arm+'Lo']=x;row[arm+'Hi']=y
                for arm,ref in ('RH','CH','CR','CV'):
                    x,y=row[arm+'Lo'],row[arm+'Hi']
                    a1,a2=row[ref+'Lo'],row[ref+'Hi']
                    row[arm+ref+'Lo']=x/a2 if min(x,a1)>=1. else None
                    row[arm+ref+'Hi']=y/a1 if min(x,a1)>=1. else None
                collected.append(row)
    return collected
def compute(base,dest,tag,depth=17,names=None):
    dest.mkdir(parents=True,exist_ok=True)
    trace=[]
    groups=['04','other','side','normal','sector']
    out=search(base,tag,names or groups,depth,trace)
    table(dest/(tag+'_populations.csv'),out)
    table(dest/(tag+'_search.csv'),trace)
    if not names:table(dest/(tag+'_joint.csv'),joint_bounds(out))
if __name__=='__main__':compute(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],int(sys.argv[4]),sys.argv[5:])
