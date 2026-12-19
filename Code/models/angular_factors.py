from reconcile import bytarget
from phase import *
def calculate(rates,output):
    output.mkdir(exist_ok=True,parents=True)
    ledger=[]
    for A,B,W in [('L0','H0','DNV'),('L1','H1','IIW')]:
        group=[[load(code,ch,rates,1,250) for ch in ['main_W3','side_W3','weld_'+W+'_normal']]for code in (A,B)]
        ages={}
        for step in [100,1]:
            p,s,w=group[0]
            peak=max(float(p[:,:,::step].max()),float(s[:,:,::step].max()),float(w.max()))
            assert peak==p[:,:,::step].max()
            ages[step]=.995/peak
        for step in [100,1]:
            (p,s,w),(u,s1,w1)=[(p0[:,:,::step],s0[:,:,::step],w0)for p0,s0,w0 in group]
            width=p.shape[-1]
            for code,n in ages.items():
                assert n*max(p.max(),s.max(),w.max())<1.
                side=float(1./(s1/(1.-n*s)).max())
                toe=float(1./(w1/(1.-n*w)).max())
                h,f=htimes(p,u,n)
                for stride in ([100,1]if step==code==1 else [100]):
                    indices=np.arange(width//2-width//8,width//2+width//8+1,stride//step)
                    segment=h[:,indices]
                    lo,up=bytarget(segment,f,min(side,toe))
                    j=int(np.argmax(lo))
                    b=np.min(np.delete(segment,j,axis=0))
                    endpoints=dict(main=b,fresh=f[j],side=side,toe=toe)
                    cap=min(endpoints.values())
                    who=min(endpoints,key=endpoints.get)
                    shift=int(indices[segment[j].argmax()])-width//2
                    future=np.roll(u[j],-shift,axis=1)
                    Q=future/(1.-p[j]*n)
                    section,theta=np.unravel_index(np.argmax(Q),Q.shape)
                    horizon=1./Q.max()
                    gain=cap/horizon
                    assert np.isclose(horizon,segment[j].max(),rtol=1.e-12)
                    assert np.isclose(max(1.,gain),lo[j],rtol=1.e-12)
                    angle=(theta-width//2)*.025*step
                    Acoef=1./future[section,theta]
                    prior=p[j,section,theta]
                    assert j==2 and section==9
                    assert who in ('side','toe')
                    prior_r,next_r=(s,s1)if who=='side'else(w,w1)
                    at=np.argmax(next_r/(1.-n*prior_r))
                    prior_r,next_r=prior_r.flat[at],next_r.flat[at]
                    assert np.isclose((1.-n*prior_r)/next_r,cap,rtol=1.e-12)
                    slope=prior/(1.-n*prior)-prior_r/(1.-n*prior_r)
                    for z in (n-.01,n+.01):
                        local=(1.-z*prior_r)/next_r/((1.-z*prior)*Acoef)
                        predicted=gain*(1.+(z-n)*slope*(1.-n*prior)/(1.-z*prior))
                        assert abs(local-predicted)<1.e-12
                    ledger.append(dict(old=A,future=B,weld=W,law='W3',view='normal',radius=45,fraction=.995,material=.025*step,clock=.025*code,shiftStep=.025*stride,age=n,priorAtPeak=n*p.max(),site=j+1,section=j*10+section+1,phi=shift*.025*step,theta=angle,spent=n*p[j,section,theta],futureRate=future[section,theta],retained=horizon,cap=cap,competitor=who,spentOutside=n*prior_r,otherRate=next_r,logSlope=slope,**endpoints,lower=lo[j],upper=up.max()))
                    print(A,step,code,stride,n,j+1,who,shift*.025*step,angle,horizon,cap,lo[j],flush=True)
        del group
    table(output/'angular_factors.csv',ledger)
def verify(folder,choices,dense):
    from response import rows
    T=rows(folder/'angular_factors.csv')
    samples=rows(choices/'continuum_points.csv')
    edges=rows(dense/'screen_direct.csv')
    assert len(T)==10
    for j in [0,5]:
        for q,lookup in [(j,samples),(j+4,edges)]:
            r=T[q]
            use=[v for v in lookup if all(v[k]==r[k] for k in ('old','future','weld','view'))and v['bolt']=='W3'and float(v['fraction'if q==j else 'x'])==.995 and float(v['radius'])==45]
            assert len(use)==1
            if q==j:
                assert abs(float(use[0]['coarse'])-float(r['lower']))<=3.e-11
                continue
            for var,item in [('n','age'),('lower','lower'),('upper','upper'),('side','side'),('toe','toe')]:
                assert math.isclose(float(use[0][var]),float(r[item]),rel_tol=3.e-11)
        for col in ('theta','phi','lower','retained','cap'):
            assert T[j+3][col]==T[j+4][col]
    print('Paired material and exposure grids',len(T),flush=True)
if __name__=='__main__':calculate(Path(sys.argv[1]),Path(sys.argv[2]))
