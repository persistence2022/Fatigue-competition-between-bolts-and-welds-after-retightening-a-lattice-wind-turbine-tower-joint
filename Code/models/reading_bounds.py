from phase_window import *
def scan_groups(c,cv,phase,exposure,degree=0.,level=14,include=None):
    nd=c[0][0].shape[1]//10
    parts=np.arange(nd)if include is None else np.array(include,dtype=int)
    idx=(10*parts[:,None]+np.arange(10)).ravel()
    ij=np.repeat(idx,144);z=np.tile(np.arange(-178.75,180.,2.5),len(idx));h=1.25
    upper=np.full(nd,np.inf);angles=np.zeros(nd);sec=np.full(nd,-1,dtype=int)
    for i in range(level+1):
        active=np.zeros(len(ij),dtype=bool)
        lo=upper.copy();pieces=[]
        for k in range(0,len(z),5400):
            a=slice(k,k+5400)
            t=ij[a];v=z[a];g=t//10
            pl,ph=rate(c,t,v,h,cv)
            with np.errstate(divide='ignore',invalid='raise'):
                if phase is None:l=1./ph;u=1./pl
                else:
                    ul,uh=rate(c,t,v+phase,h+degree,cv)
                    l=(1-exposure[1]*ph)/uh;u=(1-exposure[0]*pl)/ul
            assert np.all(l>0)&np.all(u>=l)
            np.minimum.at(lo,g,l)
            for q in np.unique(g):
                sel=np.flatnonzero(g==q);j=sel[u[sel].argmin()]
                if u[j]<upper[q]:upper[q]=u[j];angles[q]=v[j];sec[q]=t[j]
            pieces.append(l)
        active=np.concatenate(pieces)<=upper[ij//10]
        assert np.all(lo[parts]<=upper[parts]) and np.all(np.isfinite(upper[parts]))
        if i==level or not active.any():break
        h*=.5;ij=np.repeat(ij[active],2);z=(z[active,None]+np.array([-h,h])).ravel()
    return lo,upper,sec,angles
def study(base,dest,accuracy=14):
    dest.mkdir(exist_ok=True,parents=True)
    f=dict(np.load(base/'histories/L1.npz'))
    c=coeff(f,'main',False);curves=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    cv=curves['main_W3']
    l,u,sec,ang=scan_groups(c,cv,None,None,level=accuracy)
    assert l.argmin()==u.argmin()==2
    n0=.9*l.min();n1=.9*u.min();traces=[]
    x=coeff(f,'side',False)
    def sidePrior(t,z,h):
        with np.errstate(divide='ignore'):return 1./rate(x,t,z,h,curves['side_W3'])[::-1]
    low,_,_=minimize(np.arange(720),np.arange(-178.75,180.,2.5),1.25,sidePrior,5,'side',traces)
    we=coeff(f,'DNV',False)
    toe=1./rate(we,np.arange(we[0][0].shape[1]),np.zeros(we[0][0].shape[1]),0.,curves['weld'])[1].max()
    assert min(low,toe)>u[2]
    B=min(low,toe)-n1
    records=[];effect=[]
    target=2;sites=np.array([0,1,2,3,19,20,22]);others=sites[sites!=target]
    x0,x1,_,_=scan_groups(c,cv,-180.,[n0,n1],level=accuracy,include=[target])
    for centre in [-150.,150.]:
        order=np.arange(24)
        x,y,s,a=scan_groups(c,cv,centre,[n0,n1],level=accuracy)
        other=order!=target
        missingLo=l-n1;missingHi=u-n0
        for k in order:
            records.append(dict(centre=centre,nLo=n0,nHi=n1,site=k+1,observed=int(k in sites),closedLo=x[k],closedHi=y[k],freeLo=missingLo[k],freeHi=missingHi[k],freshLo=l[k],freshHi=u[k],nonmainLo=B,section=s[k]+1,angle=a[k]))
        def criterion(alpha,beta,m,a0,mode,omitted=0,subset=sites):
            known=np.isin(order,subset)&(order!=omitted-1)
            z=np.where(known,alpha,missingLo);v=np.where(known,beta,missingHi)
            z[target]=alpha[target]if known[target]else x0[target]
            v[target]=beta[target]if known[target]else x1[target]
            caplo=min(l[target],B,z[other].min());caphi=min(u[target],v[other].min())
            lower=max(1.,caplo/v[target]);upper=max(1.,caphi/z[target])
            assert lower<=upper
            effect.append(dict(centre=centre,radius=a0,mode=mode,omitted=omitted,ratioLo=lower,ratioHi=upper,targetLo=z[target],targetHi=v[target],capLo=caplo,capHi=caphi,slack=caplo-1.1*v[target],angles=m))
            print(centre,mode,omitted,lower,upper,flush=True)
            return lower,upper
        assert criterion(x,y,'common',0.,'seven')[0]>1.10
        for k in sites:
            assert criterion(x,y,'target at half turn if unobserved, free competitor at zero',0.,'omission',int(k+1),order)[1]<=1.10
        for r in ([.005,.01,.0115] if centre<0 else [.005,.01,.0135]):
            a1,a2,_,_=scan_groups(c,cv,centre,[n0,n1],degree=r,level=min(12,accuracy),include=sites)
            if r>.005:
                k=[2,20]
                z1,z2,_,_=scan_groups(c,cv,centre,[n0,n1],degree=r,level=accuracy,include=k)
                a1[k]=z1[k];a2[k]=z2[k]
            criterion(a1,a2,'independent',r,'seven_interval')
        for radius in ([.0125,.05] if centre<0 else [.015,.05]):
            zs=[x];vs=[y]
            for r in [-radius,radius]:
                a1,a2,_,_=scan_groups(c,cv,centre+r,[n0,n1],level=accuracy,include=sites)
                zs.append(a1);vs.append(a2)
            z0=np.stack(zs);z1=np.stack(vs)
            rule=z1.argmin(0);rule[target]=z0[:,target].argmax()
            offsets=np.array([0.,-radius,radius])[rule]
            pos=rule,order
            value=criterion(z0[pos],z1[pos],' '.join(str(k)for k in centre+offsets),radius,'all_witness',0,order)
            assert value[1]<1.1
    table(dest/'reading_enclosure.csv',records);table(dest/'reading_limits.csv',effect)
if __name__=='__main__':study(Path(sys.argv[1]),Path(sys.argv[2]),*[int(x) for x in sys.argv[3:]])
