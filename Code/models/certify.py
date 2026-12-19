from domains import *

def exterior(parts,curve,key,a,b,P,U,n,x,cap,depth):
    if a==b:return P[:,None]/(1.-np.minimum(P[:,None]*n,x))
    A=channel(parts[a],key)
    B=channel(parts[b],key)
    I,t,h=axes(parts[a],key)
    lo=np.full(n.shape[1],U[0]);hi=U[1]/(1.-np.minimum(n[1]*P[1],x))
    for j in range(depth+1):
        p=bounds(A,I,t,h,curve)
        u=bounds(B,I,t,h,curve)
        assert (p[0]<=P[1]).all()and(u[0]<=U[1]).all()
        q=u[0]/(1.-n[0,:,None]*p[0])
        r=np.minimum(U[1],u[1])/(1.-np.minimum(x[:,None],n[1,:,None]*np.minimum(p[1],P[1])))
        lo=np.maximum(lo,q.max(-1));hi=np.maximum(cap,np.minimum(hi,r.max(-1)))
        assert np.all(lo<=hi*(1.+1.e-12))
        live=(r>=np.maximum(lo,cap)[:,None]*(1.-1.e-13)).any(0)
        if not h or j==depth or np.all(hi<=np.maximum(lo,cap)*(1.+1.e-6)) or not live.any() or live.sum()>40000:break
        I,t,h=bisect(I,t,h,live)
    return np.stack([lo,np.maximum(hi,cap)])

def data_bounds(II,parts,curves,pair,law,view,x,absolute,depth):
    a,b=pair
    name='main_'+law
    side='side_'+law
    P,U=II[a,name],II[b,name]
    peak=np.maximum(np.maximum(II[a,side],II[a,view]),P.max(-1))
    n=x/peak[::-1,None]
    if len(absolute):
        n[:,-len(absolute):]=absolute
        x=x.copy()
        x[-len(absolute):]=absolute*peak[1]
    assert np.all(x<1.)and np.all(n[0]<=n[1])
    p=P.reshape(2,24,10)
    u=U.reshape(2,24,10)
    fresh=u.max(-1)
    upper=(u[1]/(1.-np.minimum(x[:,None,None],n[1,:,None,None]*p[1]))).max(-1)
    lower=np.broadcast_to(fresh[0],upper.shape).copy()
    align=lower.copy()
    if a==b:align=(u[0]/(1.-n[0,:,None,None]*p[0])).max(-1)
    assert (upper>=align).all()
    cap=fresh[0].max()
    other=np.maximum(II[b,side],II[b,view])
    if np.any(upper.max(-1)>np.maximum(cap,other[0])*(1.10-pad)):
        left=exterior(parts,curves[side],side,a,b,II[a,side],II[b,side],n,x,cap,depth)
        toe=exterior(parts,curves[view],view,a,b,II[a,view],II[b,view],n,x,np.maximum(cap,left[0]),depth)
        rest=np.maximum(left,toe)
    else:
        rest=np.array([np.repeat(other[0],len(x)),other[1]/(1.-x)])
    cap=np.maximum(fresh.max(-1)[:,None],rest)
    assert (cap[0]<=cap[1]).all() and cap[0].min()>0.
    core=dict(n=n,x=x,cap=cap)
    starts=np.stack([lower,upper,align,upper],axis=1)
    return core,starts

def cells(c,curve,sites,peak,step):
    index=(10*sites[:,None]+np.arange(10)).ravel()
    size=round(360./step)
    assert size%144==0 and abs(size*step-360.)<=1.e-10
    I=np.repeat(index,size)
    t=np.tile(centres(size),len(index))
    def rates(h):
        box=bounds(c,I,t,h,curve).reshape(2,len(index),size)
        np.minimum(box[1],peak[1,index,None],out=box[1])
        assert np.all(box[1]>=box[0])
        return box.reshape(2,len(sites),10,size)
    cell=rates(.5*step)
    spot=rates(0.)
    assert np.all(spot[0]>=cell[0])and np.all(spot[1]<=cell[1])
    return cell,spot

def inverse(p,u,t):
    with np.errstate(divide='ignore'):
        return 1./htimes(p,u,t)[0]
def independent(a,b,n,x,radii,step,same):
    (pa,p0),(ub,u0)=a,b
    T=n[1]
    def safe(z):return z if T==0. else np.minimum(z,x/T)
    lmin=inverse(p0[0],ub[0],n[0])
    umax=inverse(safe(pa[1]),np.maximum(np.maximum(np.roll(ub[1],1,axis=-1),np.roll(ub[1],-1,axis=-1)),ub[1]),T) if not same else None
    umin=inverse(safe(pa[1]),ub[1],T)
    lmax=inverse(p0[0],u0[0],n[0])
    width=umin.shape[-1]
    output=np.empty((len(radii),4,len(lmin)))
    for i,radius in enumerate(radii):
        m=round(radius/step)
        assert abs(radius-step*m)<1.e-9
        g=slice(width//2-m,width//2+m+1)

        output[i,0]=lmin[:,g].min(-1)if m else lmax[:,width//2]
        output[i,1]=umin[:,g].min(-1)
        output[i,2]=lmax[:,g].max(-1)
        output[i,3]=(umax[:,g].max(-1)if m and not same else umin[:,width//2])
    return output

def ratio_interval(box,cap):
    assert np.all(box[:,0]<=box[:,1]*(1.+pad)) and np.all(box[:,2]<=box[:,3]*(1.+pad))
    def other(q,base):
        s=q.copy()
        r=np.arange(len(s))
        which=q.argmax(axis=1)
        s[r,which]=0.
        z=np.broadcast_to(q.max(1)[:,None],s.shape).copy()
        z[r,which]=s.max(1)
        return np.maximum(z,base)
    def compare(j,k,i,offset):
        delta=pad*offset
        return np.maximum(1.,(box[:,j]/other(box[:,k],cap[i])).max(-1)*(1.+delta))
    q=np.stack([compare(0,3,1,-1),compare(1,2,0,1),compare(2,1,1,-1),compare(3,0,0,1)],axis=1)
    assert (q[:,0]<=q[:,1]).all()and(q[:,2]<=q[:,3]).all()
    return q
def labels(q,tau=1.1):
    return np.select([q[:,3]<tau,q[:,0]>tau,(q[:,1]<tau)&(q[:,2]>tau)],[-1,1,0],default=2)

def solve(inp,dest,depth,steps,first=0,last=15):
    cfg,curves,parts=domain(inp)
    assert cfg['tau']==1.10
    II=values(rows(dest/'material_maxima.csv'))
    results=[]
    for s,pair in enumerate(cfg['pairs']):
        if s<first or s>=last:continue
        a,b=[cfg['old'][i-1]for i in pair]
        for law in cfg['choices']:
            name='main_'+law
            todo={}
            rad=cfg['radii']
            for view in cfg['welds']:
                w,d=view.split('_')
                absolute=np.array(cfg['exampleN'] if (a,b,law)==('W225','U','W3')else [],dtype=float)
                x=np.r_[cfg['x'],np.zeros(len(absolute))]
                limited,start=data_bounds(II,parts,curves,(a,b),law,view,x,absolute,depth)
                for i,frac in enumerate(x):
                    fixed=i>=len(cfg['x'])
                    base=dict(old=a,future=b,bolt=law,weld=w,view=d,kind='absolute' if fixed else 'grid',value=limited['n'][0,i]if fixed else frac)
                    q={key:v[...,i]for key,v in limited.items()}
                    box=np.tile(start[i],(len(rad),1,1))
                    todo[view,i]=dict(**q,box=box,base=base,step=np.zeros(len(rad)))
            for step in steps:
                work={}
                focus=np.zeros(24,dtype=bool)
                for key,r in todo.items():
                    test=labels(ratio_interval(r['box'],r['cap']))==2
                    if test.any():
                        tag=(*r['n'],float(r['x']))
                        work.setdefault(tag,[]).append((key,test))
                        source=r['box'][test]
                        cut=np.maximum(r['cap'][0],np.partition(source[:,0],-2,axis=1)[:,-2])
                        focus|=np.any(source[:,3]>=cut[:,None]*(1.-pad),axis=0)
                if not work:break
                print(a,b,law,step,len(work),focus.sum(),flush=True)
                assert focus.any()
                j=np.flatnonzero(focus)
                before=cells(channel(parts[a],name),curves[name],j,II[a,name],step)
                after=before if a==b else cells(channel(parts[b],name),curves[name],j,II[b,name],step)
                for (lo,hi,x),keys in work.items():
                    values0=independent(before,after,(lo,hi),x,rad,step,a==b)
                    for key,testing in keys:
                        r=todo[key]
                        v=r['box'][:,:,j]
                        v[:,0::2]=np.maximum(v[:,0::2],values0[:,0::2])
                        v[:,1::2]=np.minimum(v[:,1::2],values0[:,1::2])
                        r['box'][:,:,j]=v
                        r['step'][testing]=step
            for r in todo.values():
                q=ratio_interval(r['box'],r['cap'])
                for i,(v,y)in enumerate(zip(q,labels(q))):
                    results.append(dict(**r['base'],radius=rad[i],nLow=r['n'][0],nHigh=r['n'][1],step=r['step'][i],loLower=v[0],hiLower=v[1],loUpper=v[2],hiUpper=v[3],classification=y))
        print(a,b,len(results),sum(y['classification']==2 for y in results),flush=True)
        table(dest/'continuum.csv',results)
if __name__=='__main__':
    solve(Path(sys.argv[1]),Path(sys.argv[2]),13,[float(k) for k in sys.argv[3].split(',')],*[int(x)for x in sys.argv[4:]])
