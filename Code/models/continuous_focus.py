from continuous_atlas import *
def extremes(a,b,p,u,n,x,site,mode,vals,c,rad,old,high,law,depth=12,budget=30000):
    bins=vals.shape[-1]
    scale=bins/360.
    step=1./scale
    alpha,beta=old
    anchored=round((c+180.)*scale)
    radius=round(rad*scale)
    kk=(anchored+np.arange(-radius,radius+1))%bins if rad<180 else np.arange(bins)
    if high:
        active=vals[1,kk]>=alpha
    else:
        active=np.min(vals[0,(kk[None,:]+np.arange(-1,2)[:,None])%bins],axis=0)<=beta
    kk=kk[active]
    if not len(kk):return old,0,0
    idx=np.arange(10*site,10*(site+1),dtype=int)
    P=p['field'][mode][:,idx]
    U=u['field'][mode][:,idx]
    left=1.-n[1]*np.minimum(P[1],p['peak'][mode,1,idx,None])
    left=np.maximum(left,1.-x)
    uc=np.minimum(U[1],u['peak'][mode,1,idx,None])
    peak=np.maximum(np.maximum(np.roll(uc,1,axis=1),np.roll(uc,-1,axis=1)),uc)
    station=[];angles=[];classes=[];phase=[]
    blocks=0
    for k in kk:
        with np.errstate(divide='ignore'):
            ratio=left/np.roll(peak,bins//2-k,axis=1)
        cut=min(vals[1,k],beta)if not high else vals[1,k]
        ix,phi=np.nonzero(ratio<=cut*(1.+eps))
        if not len(ix):continue
        classes.append(np.full(len(ix),len(phase),dtype=int))
        phase.append(k*step-180.)
        station.append(idx[ix]);angles.append(phi*step-180.)
        blocks+=len(ix)
        if blocks>budget:return old,0,blocks
    if not blocks:return old,0,0
    ph=np.asarray(phase)
    st,th,group=[np.concatenate(v)for v in (station,angles,classes)]
    h=.5*step
    d=0. if rad==0 else h
    total=0
    for turn in range(1,depth+1):
        yl=ph[group]
        q=rate_arrays(a,st,th,h,law)[mode]
        r=rate_arrays(b,st,th+yl,h+d,law)[mode]
        q[1]=np.minimum(q[1],p['peak'][mode,1,st])
        r[1]=np.minimum(r[1],u['peak'][mode,1,st])
        with np.errstate(divide='ignore'):
            low=np.maximum(1.-n[1]*q[1],1.-x)/r[1]
            upper=(1.-n[0]*q[0])/r[0]
        assert np.all(low<=upper)
        lower=np.full(len(ph),np.inf);limit=lower.copy()
        np.minimum.at(lower,group,low);np.minimum.at(limit,group,upper)
        total+=len(st)
        if high:
            sample=(abs((ph-c+180.)%360.-180.)<=rad+1.e-12)
            if sample.any():alpha=max(alpha,lower[sample].max())
            beta=min(beta,limit.max())
        else:
            sample=(abs((ph-c+180.)%360.-180.)<=rad+1.e-12)
            alpha=max(alpha,lower.min())
            if sample.any():beta=min(beta,limit[sample].min())
        assert beta>=alpha
        if beta-alpha<=alpha*5.e-7 or turn==depth:break
        live=(limit>=alpha*(1.-eps)) if high else (lower<=beta*(1.+eps))
        keep=(low<=limit[group]*(1.+eps))&live[group]
        if not high:keep&=low<=beta*(1.+eps)
        if not keep.any() or keep.sum()*(4 if d else 2)>budget:break
        keys,g=np.unique(group[keep],return_inverse=True)
        h*=.5;d*=.5
        ticks=np.array([-d,d])if d else np.array([0.])
        size=len(ticks)
        ph=(ph[keys,None]+ticks).ravel()
        st=np.repeat(st[keep],2*size)
        th=np.repeat((th[keep,None]+np.array([-h,h])).ravel(),size)
        group=np.repeat(g,2*size)*size+np.tile(np.arange(size),2*len(g))
        if rad<180.:
            alive=abs((ph-c+180.)%360.-180.)<=rad+1.e-12
            if not alive.all():
                selector=alive[group]
                assert selector.any()
                st=st[selector];th=th[selector]
                keys,group=np.unique(group[selector],return_inverse=True)
                ph=ph[keys]
    return (alpha,beta),turn,total
