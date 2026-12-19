from continuous_atlas import *
fractions=np.array([.75,.9,.95,.97,.98,.99,.995,.999])
centres=np.arange(-180.,180.,2.5)
radii=[0,15,45]
limit=1.10
margin=1.e-12
def outside(inp,p,u,n,x,a,b,depth=13):
    law=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())['side_W3']
    if a==b:
        side=1./p['other'][:,::-1,0,None]-n[:,::-1]
    else:
        v,z=components(inp,a)[1],components(inp,b)[1]
        h=1.25
        ids=np.repeat(np.arange(720),144)
        ang=np.tile(np.arange(-180.,180.,2.5),720)
        top=np.full((2,len(x)),np.inf);low=np.zeros_like(top)
        for j in range(depth+1):
            q=rate_arrays(v,ids,ang,h,law)
            r=rate_arrays(z,ids,ang,h,law)
            with np.errstate(divide='ignore'):
                lo=np.maximum(1-n[:,1,:,None]*q[:,1,None],1-x[:,None])/r[:,1,None]
                hi=(1-n[:,0,:,None]*q[:,0,None])/r[:,0,None]
            assert (lo<=hi).all()
            top=np.minimum(top,hi.min(2))
            low=np.maximum(low,lo.min(2))
            assert (low<=top).all()
            take=(lo<=top[:,:,None]).any(axis=(0,1))
            if j==depth or not take.any():break
            h*=.5
            ids=np.repeat(ids[take],2)
            ang=(ang[take,None]+np.array([-h,h])).ravel()
        side=np.stack((low,top),axis=1)
    with np.errstate(divide='ignore'):
        toe=np.min((1-n[:,::-1,:,None]*p['toe'][:,::-1,None])/u['toe'][:,::-1,None],axis=3)
    rival=np.minimum(toe,side)
    assert rival.min()>0.
    return rival
def intervals(inp,p,u,a,b,j):
    peak=p['peak'].max(-1)
    assert (peak[:,0]>np.maximum(p['other'][:,1].max(1),p['toe'][:,1].max(1))).all()
    n=fractions/peak[:,::-1,None]
    rival=outside(inp,p,u,n,fractions,a,b)
    fresh=1./u['peak'][:,::-1,10*j:10*j+10].max(2)
    q=p['peak'][:,::-1,None]
    z=u['peak'][:,::-1,None]
    with np.errstate(divide='ignore'):
        value=np.maximum(1-n[:,::-1,:,None]*q,1-fractions[:,None])/z
    free=value.reshape(2,2,len(fractions),24,10).min(-1)
    assert np.all(free[:,1]>=free[:,0]) and np.all(free>0.)
    return n,rival,fresh,free
def times(p,u,fraction,fields,ip,mode,side):
    ps,us=fields
    sections=p['stations']
    assert np.array_equal(sections,u['stations'])
    assert np.all(np.diff(sections.reshape(-1,10),axis=1)==1) and np.all(sections[::10]%10==0)
    bins=p['field'].shape[-1]
    x=p['field'][mode,1-side]
    y=u['field'][mode,1-side]
    if side==0:
        x=np.minimum(x,ps['peak'][mode,1,sections,None])
        y=np.minimum(y,us['peak'][mode,1,sections,None])
        x=np.minimum(x,fraction/ip)
    else:
        x=np.minimum(x,ps['peak'][mode,1,sections,None])
        y=np.minimum(y,us['peak'][mode,1,sections,None])
    def groups(v):return v.reshape(-1,10,bins)
    a,b=groups(x),groups(y)
    values=htimes(a,b,ip)[0]
    for k in [0,1,bins//2-1,bins-1]:
        with np.errstate(divide='ignore'):
            direct=1/(np.roll(b,bins//2-k,axis=2)/(1-ip*a)).max(axis=(1,2))
        assert np.allclose(direct,values[:,k],atol=1.e-9,rtol=3.e-13)
    return values
def package(p,u,fields,n,t,site,mode):
    vals=np.stack([times(p,u,fractions[t],fields,n[mode,1-k,t],mode,k)for k in (0,1)])
    assert np.all(vals[0]<=vals[1]) and np.isfinite(vals).all()
    tags=p['stations'][::10]//10
    target=int(np.flatnonzero(tags==site)[0])
    width=vals.shape[2]//len(centres)
    H=np.empty((2,4,len(centres)));L=np.empty((2,3,len(centres),len(tags)))
    H[:,3]=vals[:,target,:].max(1)[:,None]
    for k,r in enumerate(radii):
        span=round(r/2.5)*width
        masks=(np.arange(144)[:,None]*width+np.arange(-span,span+1))%(144*width)
        for arm in (0,1):
            H[arm,k]=vals[arm,target][masks].max(1)
            for z in range(len(tags)):L[arm,k,:,z]=vals[arm,z][masks].min(1)
    return H,L,vals
def assess(rival,fresh,free,H,L,site):
    t=H.copy()
    fr=free.copy()
    o=L.copy()
    fr[:,site]=np.inf;o[:,:,:,site]=np.inf
    fr[1]=np.minimum(fr[1],o[1].min((0,1)))
    o[0]=np.maximum(o[0],fr[0])
    assert (fr[1]>=fr[0]).all() and (o[1]>=o[0]).all()
    for k,d in enumerate([-1,1]):
        t[k]*=1.+d*eps
        fr[k]*=1.+d*eps
        o[k]*=1.+d*eps
    frw=np.minimum(np.minimum(rival,fresh)*(1.+np.array([-eps,eps])),fr.min(-1))
    non=np.minimum(rival,fresh)*(1.+np.array([-eps,eps]))
    allg=[];one=[];num=[];empty=[]
    for k in (0,1):
        z=1-k
        def test(cap,h):
            return cap > (limit+(margin if k==0 else -margin))*h
        blank=test(frw[k],t[z,-1,:])
        empty.append(np.broadcast_to(blank,(3,144)))
        allg.append(test(np.minimum(non[k],o[k].min(-1)),t[z,:3]))
        pattern=np.tile(fr[k],(24,1))
        np.fill_diagonal(pattern,np.inf)
        first=test(np.minimum(np.minimum(pattern.min(-1),o[k]),non[k]),t[z,-1,:,None])
        first[:,:,site]=test(frw[k],t[z,:3])
        one.append(first)
        def count(target):
            alpha=t[z,:3] if target else np.broadcast_to(t[z,-1],(3,144))
            feasible=test(np.minimum(non[k],o[k].min(-1)),alpha)
            need=(~test(fr[k],alpha[:,:,None])).sum(-1)
            return np.where(feasible,need+target,25)
        num.append(np.minimum(count(0),count(1)))
    pair=np.stack(num)
    everyone=np.stack(allg)
    indiv=np.stack(one)
    zero=np.stack(empty)
    assert (pair[0]>=pair[1]).all() and (indiv[0]<=indiv[1]).all()
    assert np.array_equal(pair<=24,everyone)
    assert np.array_equal(pair<=1,indiv.any(-1))
    assert np.array_equal(pair==0,zero)
    return pair,indiv,everyone,zero
from continuous_focus import extremes
def focus(p,u,cm,tar,law,n,x,R,F,A,H,L,j,mode,vals,base):
    audit=[]
    def amend(c,r,s,axis,high):
        old=axis.copy()
        axis[:],level,total=extremes(cm,tar,p,u,n,x,s,mode,vals[:,s,:],c,r,old,high,law,depth=15)
        audit.append(dict(**base,centre=c,radius=r,bolt=s+1,role='target' if high else 'rival',startLo=old[0],startHi=old[1],finalLo=axis[0],finalHi=axis[1],levels=level,cells=total))
    def doubtful():
        pair,one,_,_=assess(R,F,A,H,L,j)
        return (pair[0]!=pair[1])|(one[0]!=one[1]).any(-1)
    ask=doubtful()
    if not ask.any():return audit
    for r,m in np.argwhere(ask):
        amend(centres[m],radii[r],j,H[:,r,m],True)
    ask=doubtful()
    if not ask.any():return audit
    def uncertain(l,z):
        return (l[0]<=z[1]*limit*(1.+1.e-9))&(l[1]>=z[0]*limit*(1.-1.e-9))
    if any(uncertain(A,H[:,3,0]).any()or uncertain(L[:,r,m],H[:,3,0]).any()or uncertain(F,H[:,3,0])or uncertain(R,H[:,3,0])for r,m in np.argwhere(ask)):
        amend(0.,180.,j,H[:,3,0],True)
        H[:,3]=H[:,3,:1]
    for r,m in np.argwhere(doubtful()):
        y=L[:,r,m]
        amb=uncertain(y,H[:,r,m]) | uncertain(y,H[:,3,0])
        amb[j]=False
        for s in np.flatnonzero(amb):
            amend(centres[m],radii[r],s,y[:,s],False)
    return audit
def run(inp,cache,result,step=.25,pairs=fieldpairs):
    result.mkdir(exist_ok=True,parents=True)
    summary=[];detail=[];rank=[];bounds=[];audit=[]
    law=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())['main_W3']
    for a,b in pairs:
        j=3 if a=='W225'else 2
        p=atlas(inp,a,cache,step)
        u=p if a==b else atlas(inp,b,cache,step)
        n,rival,fresh,free=intervals(inp,p,u,a,b,j)
        cm,tar=[components(inp,s)[0]for s in [a,b]]
        print(a,b,'Ready',flush=True)
        for mode,name in enumerate(rules):
            for i,x in enumerate(fractions):
                H,L,vals=package(p,u,(p,u),n,i,j,mode)
                R=rival[mode,:,i];F=fresh[mode];A=free[mode,:,i]
                base=dict(old=a,future=b,resolution=step,input=name,x=x,target=j+1)
                audit+=focus(p,u,cm,tar,law,n[mode,:,i],x,R,F,A,H,L,j,mode,vals,base)
                number,one,every,none=assess(R,F,A,H,L,j)
                bounds.append(dict(**base,nLo=n[mode,0,i],nHi=n[mode,1,i],capLo=R[0],capHi=R[1],freshLo=F[0],freshHi=F[1],unknownLo=H[0,3,0],unknownHi=H[1,3,0]))
                for r,radius in enumerate(radii):
                    common=dict(**base,radius=radius)
                    item=dict(**common,stable=int(sum(number[0,r]==number[1,r])))
                    for k,s in enumerate(['Guaranteed','Possible']):
                        v=one[k,r].sum(axis=0)
                        for q in range(24):
                            rank.append(dict(**common,mode=s,site=q+1,success=v[q]))
                        item.update({label+s:y for label,y in [('unknown',none[k,r].sum()),('rule',v[j]),('fixed',v[2]),('any',np.sum(number[k,r]<=1)),('all',every[k,r].sum())]})
                    summary.append(item)
                    for m,c in enumerate(centres):
                        f=lambda k:sum(int(v)<<t for t,v in enumerate(one[k,r,m]))
                        detail.append(dict(**common,centre=c,targetMaxLo=H[0,r,m],targetMaxHi=H[1,r,m],optimistic=number[1,r,m],conservative=number[0,r,m],guaranteedMask=f(0),possibleMask=f(1)))
            col=[q for q in summary if q['old']==a and q['future']==b and q['input']==name]
            print(a,b,name,len(col),sum(q['stable']for q in col),[sum(int(q[k+t]) for q in col) for k in ['rule','fixed','any','all']for t in ['Guaranteed','Possible']],flush=True)
        for label,records0 in [('targets',bounds),('counts',summary),('reports',detail),('sites',rank),('refinements',audit)]:
            if records0:table(result/('continuous_'+label+'.csv'),records0)
if __name__=='__main__':
    run(*[Path(s)for s in sys.argv[1:4]],*[float(s)for s in sys.argv[4:]])
