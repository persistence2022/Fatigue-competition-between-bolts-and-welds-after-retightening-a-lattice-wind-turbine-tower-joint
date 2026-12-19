from pathlib import Path
import sys,math,json
import numpy as np
from response import applied,rows
from paths import firstrecord
from recover import stress,table
from window_selection import load_records
from range_enclosure import half_ranges

def amplitude(y,name,thick):
    a,b,c=np.moveaxis(y,-1,0)
    if name in ['04','other','side']:
        r=12.095 if name=='side' else 21.653
        return (np.abs(a)+4.*np.hypot(b,c)/r)/(np.pi*r*r)
    k=np.maximum(1.,thick/25.)**.2
    if name=='normal':return k*abs(a)
    mean=(a+b)/2
    dev=(a-b)/2
    both=abs(mean-.5*dev)+np.sqrt(.75)*abs(c)
    phi=np.arctan2(c,dev)
    pos=np.abs(phi)<=2.*np.pi/3.+1.e-13
    neg=np.abs(phi)>=np.pi/3.-1.e-13
    w=np.hypot(dev,c)
    return k*np.maximum(both,np.maximum(abs(mean+w)*pos,abs(mean-w)*neg))

def limit(y,c):
    t=c['lower_range_MPa'][0]
    a,b=[10.**(-x)for x in c['log10A']]
    return np.where(y<t,y**4*b,np.maximum(y*y*a,t**4*b))

def cost(n,r,v,e,c,coarse=False):
    radius=r+2*e+1.e-9
    tv=n*radius
    if not coarse:tv=np.minimum(tv,v+n*(2*e+1.e-9))
    return .5*tv*limit(radius,c)*(1.+1.e-11)

def tolerance(n,r,v,b,c,coarse=False):
    lo=np.zeros_like(r);hi=np.full_like(r,1.e3)
    assert (cost(n,r,v,hi,c,coarse)>b).all()
    for i in range(53):
        mid=(lo+hi)*.5
        below=cost(n,r,v,mid,c,coarse)<b
        lo=np.where(below,mid,lo);hi=np.where(below,hi,mid)
    assert ((lo==0)|(cost(n,r,v,lo,c,coarse)<b)).all()
    assert (cost(n,r,v,hi,c,coarse)>=b).all()
    return lo

def total_variation():
    from itertools import product
    x=np.array(list(product(range(4),repeat=8)),float).T
    assert np.array_equal(half_ranges(x).sum(0),np.abs(np.diff(x,axis=0)).sum(0))
    rng=np.random.default_rng(9261)
    for q in (14,70,173):
        v=rng.normal(size=(q,512))
        assert np.allclose(half_ranges(v).sum(0),np.abs(np.diff(v,axis=0)).sum(0),rtol=1.e-13)
    y=rng.normal(size=(7,166,3))
    th=np.linspace(12.,69.,166)
    for name in ['04','other','side','normal','sector']:
        lo=amplitude(y,name,th)
        angles=np.arange(-60.,60.01,.2) if name=='sector' else np.array([0.]) if name=='normal'else np.arange(-180.,180.,.4)
        values=stress(y,'DNV' if name in ('normal','sector')else 'side' if name=='side'else 'main',angles,th)
        assert np.allclose(lo,np.abs(values).max(-1),rtol=2.e-5,atol=1.e-12)
    print('Variation and angular support',len(x.T),flush=True)

def summarize(inp,archive,ref,dest,names):
    total_variation()
    assert len(names)>=3 and len(set(names))==len(names)
    dest.mkdir(exist_ok=True,parents=True)
    thick=np.load(inp/'histories/W225.npz')['DNV_thickness']
    rules=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())
    prior=rows(ref/'full_populations.csv')
    vertices=rows(archive/'vertices.csv')
    groups=['04','other','side','normal','sector']
    floors={g:min(float(r['low'])for r in prior if r['key']=='prior' and r['group']==g) for g in groups}
    catalog,raw=load_records(inp/'loading/inputs')
    label={tag:next(r['dlc']for r in vertices if r['case']==tag)for tag in names}
    data={};observed=[];results=[];events=[];reserves=[];splits=[];secondary=[]
    extra=[tag for tag in ('D1c','D1d') if 'D1'in names and any(r['case']==tag for r in vertices) and (inp/('response/'+tag+'H.npz')).is_file()]
    for tag in names+extra:
        v=firstrecord(inp,tag+'H')
        a=np.load(inp/('response/'+tag+'H.npz'))
        load=applied(a,tag+'H',vertices)
        load[:,1]*=.001
        x=np.vstack([np.zeros(2),load])
        s=np.concatenate([v['beam'],v['DNV']],axis=1)
        knots=v['vertex']
        assert len(x)==len(s) and len(knots)=={'D1c':9,'D1d':81}.get(tag,17)
        assert np.allclose(x[knots],[[float(r['q']),.001*float(r['Mz_kNm'])] for r in vertices if r['case']==tag],rtol=1.e-13,atol=1.e-13)
        z=(s-s[:1]).reshape(len(s),-1)
        data[tag]=(x,z,knots)
    for name in names:
        train=[data[t] for t in names if t!=name]
        x,z,knots=data[name]
        X=np.vstack([q[idx]for q,y,idx in train])
        Y=np.vstack([y[idx]for q,y,idx in train])
        assert len(X)==17*(len(names)-1)
        sel=[j for j,r in enumerate(catalog)if r['dlc']==label[name]]
        counts=np.array([len(raw[i])for i in sel])
        allx=[np.concatenate((np.zeros((1,2)),raw[j][:,1:]/[-33700.,1000.])) for j in sel]
        ranges=np.vstack([np.ptp(l,axis=0)for l in allx])
        variations=np.vstack([np.abs(np.diff(l,axis=0)).sum(axis=0)for l in allx])
        assert np.all(ranges<=variations+1.e-12)
        for model,ncols in [('bending',1),('paired',2)]:
            u=X[:,:ncols]
            beta=np.linalg.lstsq(u,Y,rcond=None)
            assert beta[2]==ncols
            coef=np.zeros((2,z.shape[1]));coef[:ncols]=beta[0]
            assert np.allclose(coef[:ncols],np.linalg.solve(u.T@u,u.T@Y),rtol=1.e-9,atol=1.e-8)
            base=dict(case=name,dlc=label[name],model=model)
            splits.append(dict(**base,fitKnots=len(u),testStates=len(x)-1,condition=np.linalg.cond(u)))
            inner={}
            for validation in names:
                if len(names)<3 or validation==name:continue
                sub=[data[t]for t in names if t!=name and t!=validation]
                innerX=np.vstack([q[idx]for q,y,idx in sub])[:,:ncols]
                innerY=np.vstack([y[idx]for q,y,idx in sub])
                ins=np.linalg.lstsq(innerX,innerY,rcond=None)
                assert ins[2]==ncols and len(innerX)==17*(len(names)-2)
                preview,signal,_=data[validation]
                inner[validation]=signal-preview[:,:ncols]@ins[0]
            groupdata={}
            for g in groups:
                pair=g in ['normal','sector']
                curve=rules['weld' if pair else 'side_W3' if g=='side' else 'main_W3']
                sec=(slice(960,None) if pair else slice(240,960) if g=='side' else slice(30,40) if g=='04' else np.r_[0:30,40:240])
                def part(a):return a.reshape(len(a),-1,3)[:,sec,:]
                scale=amplitude(part(coef),g,thick).max(axis=1)
                residual=amplitude(part(z-x@coef),g,thick)
                err=residual.max()+1.e-9
                validation={t:amplitude(part(signal),g,thick).max()+1.e-9 for t,signal in inner.items()}
                for t,e in validation.items():
                    reserves.append(dict(**base,group=g,innerClass=t,fitClasses=len(names)-2,errorMPa=e))
                scale0=max(validation.values())
                if name=='D1':
                    for tag in extra:
                        xx,zz,ii=data[tag]
                        e0=amplitude(part(zz-xx@coef),g,thick)
                        secondary.append(dict(**base,group=g,knots=len(ii),errorMPa=e0.max()+1.e-9,knotErrorMPa=e0[ii].max(),innerMPa=scale0))
                norm=amplitude(part(z),g,thick)
                act=amplitude(np.diff(part(z),axis=0),g,thick)
                tr=np.ptp(x,axis=0)@scale
                tv=np.abs(np.diff(x,axis=0)).sum(0)@scale
                assert np.all(act<=np.abs(np.diff(x,axis=0))@scale[:,None]+2*err)
                assert (norm<=np.abs(x)@scale[:,None]+err).all()
                nr=len(x)-1
                ub=cost(nr,tr,tv,err,curve)
                assert act.sum(axis=0).max()<=tv+2.*nr*err
                if (archive/'window_populations.csv').exists():
                    active=['03','05','19','20','21','unadjusted']if g=='other'else [g]
                    refgroup=[r for r in rows(archive/'window_populations.csv')if r['case']==name and r['scope']=='complete'and r['arm']=='H'and r['group']in active]
                    assert len(refgroup)==len(active)
                    actual=max(float(r['damage'])for r in refgroup)
                    assert actual<=ub
                else:actual=None
                observed.append(dict(**base,group=g,priorLo=floors[g],slopeQ=scale[0],slopeT_MNm=scale[1],testErrorMPa=err,innerMPa=scale0,outside=int(err>scale0),knotErrorMPa=residual[knots].max(),stressUpperMPa=tr+2*err,variationUpper=tv+2*nr*err,observedDamage=actual,damageUpper=ub))
                r=ranges@scale
                v=variations@scale
                temp={}
                for n in [44522,44523,44524]:
                    b=1.-n/floors[g]
                    assert b>0
                    ec=tolerance(counts,r,v,b,curve,True)
                    ev=tolerance(counts,r,v,b,curve)
                    assert (ev>=ec-1.e-11).all()
                    growth=ev/err
                    calibration=cost(counts,r,v,scale0,curve)
                    temp[n]=dict(allowance=ev,factor=growth,inner=calibration/b)
                    series=[cost(counts,r,v,err*t,curve) for t in [0.,1.,2.]]
                    coarse=cost(counts,r,v,err,curve,True)
                    assert np.all(coarse>=series[1]) and np.all((ev>err)==(series[1]<b)) and np.all((ec>err)==(coarse<b))
                    for idx,j in enumerate(sel):
                        record=catalog[j]['member']
                        results.append(dict(**base,member=record,group=g,n=n,steps=counts[idx],rangeBound=r[idx],variationBound=v[idx],reserve=b,noError=series[0][idx],atObserved=series[1][idx],doubleError=series[2][idx],countBound=coarse[idx],innerBound=calibration[idx],innerMPa=scale0,errorMPa=err,allowedByCountMPa=ec[idx],allowedByVariationMPa=ev[idx],factor=growth[idx]))
                    temp[n].update(coarse=ec/err,start=series[0]/b,atRef=series[1]/b,twice=series[2]/b)
                groupdata[g]=temp
            for n in [44522,44523,44524]:
                for view in ['normal','sector']:
                    pop=['04','other','side',view]
                    stack=lambda v:np.vstack([groupdata[g][n][v] for g in pop])
                    p=stack('factor');l=stack('coarse');u=stack('start');r=stack('atRef');d=stack('twice');q0=stack('inner');ds=stack('allowance')
                    for idx,j in enumerate(sel):
                        k=int(np.argmin(p[:,idx]))
                        events.append(dict(**base,view=view,n=n,member=catalog[j]['member'],steps=counts[idx],countFactor=min(l[:,idx]),factor=p[k,idx],binding=pop[k],tolerableMPa=min(ds[:,idx]),innerRatio=max(q0[:,idx]),noErrorRatio=max(u[:,idx]),observedRatio=max(r[:,idx]),twiceRatio=max(d[:,idx])))
        print(name,len(sel),flush=True)
    if reserves:table(dest/'record_inner.csv',reserves)
    if secondary:table(dest/'record_resolution.csv',secondary)
    for name,data in [('record_fits',splits),('record_error',observed),('record_capacities',results),('record_indicators',events)]:
        table(dest/(name+'.csv'),data)
if __name__=='__main__':summarize(*[Path(p) for p in sys.argv[1:5]],sys.argv[5:])
