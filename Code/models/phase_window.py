from range_enclosure import *
from response import rows
def coeff(records,pop,propagate):
    if pop in ('main','side'):
        beam=records['beam'][:,:240] if pop=='main' else records['beam'][:,240:]
        err=quantization(beam,pop)if propagate else None
        return coefficients(beam,pop,None),err
    return coefficients(records[pop],'DNV',records[pop+'_thickness']),None
def rate(c,ix,u,h,cv):
    return bound(c[0],ix,u,h,cv,c[1])[-1]
def limits(c,idx,cv,step=.05):
    starts=np.repeat(idx,round(360/step));mid=-180.+step*.5+step*np.tile(np.arange(round(360/step)),len(idx))
    upper=np.full((len(idx),),-np.inf)
    for k in range(0,len(starts),3000):
        z=slice(k,k+3000)
        sel=starts[z];b=rate(c,sel,mid[z],step*.5,cv)[1]
        np.maximum.at(upper,np.searchsorted(idx,sel),b)
    assert np.all(upper>0.)
    return upper
def minimize(idx,grid,h,rule,depth,label,ledger):
    left=np.repeat(idx,len(grid));mid=np.tile(grid,len(idx))
    upper=np.inf;who=None
    for i in range(depth+1):
        take=np.zeros(len(mid),bool);lower=upper
        for k in range(0,len(mid),3000):
            s=slice(k,k+3000)
            a,b=rule(left[s],mid[s],h)
            assert not np.any(np.isnan(a)|np.isnan(b)) and np.all(a<=b*(1.+1.e-12))
            ij=b.argmin()
            if b[ij]<upper:
                upper=b[ij];who=(int(left[s][ij]),mid[s][ij])
            lower=min(lower,a.min())
            take[s]=a<=upper
        assert who is not None and lower>0.
        ledger.append(dict(quantity=label,level=i,cells=len(left),half=h,low=lower,high=upper,station=who[0],angle=who[1]))
        if not h or not take.any() or i==depth:break
        h*=.5;left=np.repeat(left[take],2);mid=(mid[take,None]+np.array([-h,h])).ravel()
    return lower,upper,who
def evaluate(base,archive,out,depth=19,propagate=0):
    suffix='_rounded' if propagate else ''
    out.mkdir(exist_ok=True,parents=True)
    P,U=[dict(np.load(base/'histories'/(s+'.npz')))for s in ['W225','U']]
    cur=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    pc,uc=coeff(P,'main',propagate),coeff(U,'main',propagate)
    L=rows(archive/'full_populations.csv')
    pri=next(r for r in L if r['mode']==('quantized' if propagate else 'fixed') and r['group']=='04' and r['key']=='prior')
    assert pri['sample']=='M04/40'
    a=float(pri['angle']);i=np.array([39])
    nmax=float(pri['high'])+1.e-6
    cv=cur['main_W3']
    pL=rate(pc,i,np.array([a]),0.,cv)[0,0]
    target=np.arange(30,40);other=np.r_[0:30,40:240]
    log=[];witness=[];result=[]
    def circ():return np.arange(-178.75,180.,2.5)
    def sec():return np.arange(-58.75,60.,2.5)
    lowU,highU,site=minimize(i,circ(),1.25,lambda j,z,h: rate(uc,j,z,h,cv),depth,'minimumFuture',log)
    phi=(site[1]-a+180.)%360.-180.
    print('Rate minimum',lowU,highU,site,'shift',phi,flush=True)
    pU=limits(pc,other,cv)
    uU=limits(uc,np.arange(240),cv)
    rival=np.min((1.-pU*nmax)/uU[other])
    fresh=1./uU[target].max()
    assert rival>0 and fresh>0
    print('Competitor lower bounds',rival,fresh,flush=True)
    all_bounds={}
    for name in ['side','DNV_normal','DNV_sector','IIW_normal','IIW_sector']:
        ch=name.split('_')[0]
        p=coeff(P,ch,propagate);u=coeff(U,ch,propagate)
        law=cur['side_W3' if ch=='side' else 'weld']
        def obj(j,z,h):
            l,r=rate(p,j,z,h,law);v,w=rate(u,j,z,h,law)
            assert np.all(r*nmax<1.)
            return np.divide(1.-nmax*r,w,out=np.full_like(w,np.inf),where=w>0),np.divide(1.-nmax*l,v,out=np.full_like(v,np.inf),where=v>0)
        grid,h=(circ(),1.25)if ch=='side'else (sec(),1.25)if 'sector'in name else (np.zeros(1),0.)
        lb,ub,(k,angle)=minimize(np.arange(p[0][0].shape[1]),grid,h,obj,depth,name,log)
        args=np.array([k]),np.array([angle]),0.,law
        pl=rate(p,*args)[0,0];ul=rate(u,*args)[0,0]
        assert pl>0 and ul>0
        all_bounds[name]=lb,ub,(k,angle),pl,ul
        witness.append(dict(channel=name,station=k,angle=angle,capLow=lb,capHigh=ub,priorLow=pl,futureLow=ul))
        print(name,lb,ub,flush=True)
    tau=1.10
    for weld in ['DNV_normal','DNV_sector','IIW_normal','IIW_sector']:
        cap,hi,station,pp,uu=min(all_bounds['side'],all_bounds[weld])
        assert min(rival,fresh)>hi
        good=(1.-cap*lowU/tau)/pL
        assert good<nmax
        A=1./uu;B=pp/uu
        assert A*uU[target].max()/tau<1.
        def fail(j,z,h):
            l,r=rate(pc,j,z,h,cv);v,w=rate(uc,j,z+phi,h,cv)
            def start(p,u):
                ds=p-u*B/tau
                with np.errstate(divide='ignore'):
                    va=(1.-u*A/tau)/ds
                    return np.where(ds>0,np.minimum(nmax,va),nmax)
            assert np.all(w*A/tau<1)
            return start(r,w),start(l,v)
        bad,q,_=minimize(target,circ(),1.25,fail,depth,'onset_'+weld,log)
        assert bad<=good
        result.append(dict(profile=weld,tau=tau,priorLo=float(pri['low']),priorHi=float(pri['high']),priorAngle=a,priorRateLo=pL,shift=phi,minimumRateLo=lowU,minimumRateHi=highU,rivalCapLo=rival,newCapLo=fresh,competitionLo=cap,point=str(station[0])+'/'+str(station[1]),priorWitness=pp,futureWitness=uu,endFailure=bad,startSuccess=good,widthMin=float(pri['low'])-good,widthMax=float(pri['high'])-bad,firstInteger=math.floor(good)+1,lastInteger=math.ceil(float(pri['low']))-1))
        print(weld,'onset interval',bad,good,flush=True)
    table(out/('phase_window'+suffix+'.csv'),result);table(out/('competing_witness'+suffix+'.csv'),witness);table(out/('angular_minima'+suffix+'.csv'),log)
if __name__=='__main__':evaluate(*[Path(x)for x in sys.argv[1:4]],*[int(v)for v in sys.argv[4:]])
