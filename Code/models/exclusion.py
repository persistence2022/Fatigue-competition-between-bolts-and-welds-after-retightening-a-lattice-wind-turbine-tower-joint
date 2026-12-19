from pathlib import Path
from fractions import Fraction
import sys,json,itertools
import numpy as np
from phase import load
from phase_window import coeff
from range_enclosure import half_ranges,increment
from recover import table
from response import rows

def damage(values,error,curve):
    knee=curve['lower_range_MPa'][0]
    cut=curve['cutoff_MPa']
    assert curve['slopes']==[3,5] and 0.<=cut<knee
    a,b=curve['log10A']
    sides=[knee**3*10.**(-a),knee**5*10.**(-b)]
    r=half_ranges(values)
    hit=np.any(r>0.,axis=1)
    missing=len(r)-int(hit.sum())
    r=r[hit]
    left=np.maximum(0.,r-error)
    right=r+error
    both=(left<knee)&(right>=knee)
    lo=np.where(both,np.minimum(increment(left,curve),min(sides)),increment(left,curve))
    hi=np.where(both,np.maximum(increment(right,curve),max(sides)),increment(right,curve))
    extra=np.where(error>=knee,np.maximum(increment(error,curve),max(sides)),increment(error,curve))
    low=np.where(left>=cut,lo,0.).sum(0)
    high=np.where(right>=cut,hi,0.).sum(0)+missing*np.where(error>=cut,extra,0.)
    return np.stack([low*(.5-1.e-11),high*(.5+1.e-11)])

def bounds(channel,i,angle,half,curve):
    (a,b,c,k),pad=channel
    out=np.empty((2,len(i)))
    for f in range(0,len(i),2048):
        sl=slice(f,f+2048)
        g=i[sl]
        t=k*np.deg2rad(angle[sl])
        y=a[:,g]+b[:,g]*np.sin(t)+c[:,g]*np.cos(t)
        h=k*np.deg2rad(half)
        d=np.ptp(b[:,g]*np.cos(t)-c[:,g]*np.sin(t),axis=0)
        z=np.hypot(np.ptp(b[:,g],axis=0),np.ptp(c[:,g],axis=0))
        e=h*d+.5*h*h*z+1.e-9
        if pad is not None:e+=2.*pad[:,g].max(0)
        out[:,sl]=damage(y,e,curve)
    assert (out[1]>=out[0]).all()
    return out

def levels(channel,curve,depth):
    alpha=1.25
    index=np.repeat(np.arange(240),144)
    az=np.tile(-180.+alpha+2.*alpha*np.arange(144),240)
    L=np.zeros(240)
    U=np.full(240,np.inf)
    for j in range(depth+1):
        x,y=bounds(channel,index,az,alpha,curve)
        np.maximum.at(L,index,x)
        q=L.copy()
        np.maximum.at(q,index,y)
        U=np.minimum(U,q)
        assert np.all(U>=L)
        use=(y>L[index])&(y>0.)
        if j==depth or not use.any() or use.sum()>=110000:break
        alpha*=.5
        az=(az[use,None]+np.array([-alpha,alpha])).ravel()
        index=np.repeat(index[use],2)
    return L,U,j

def reference(channels,curve,u,az):
    prior,future=channels
    b0=bounds(prior,u,az,0.,curve)
    b1=bounds(future,u,az,0.,curve)
    return b0,b1

def anchors(mats,rates,ab,key,view,cv):
    pa,pb=ab
    def read(which,q):
        v=load(q,key if which=='side' else 'weld_'+view,rates,10)
        return v.reshape(-1,v.shape[-1]) if v.ndim>=2 else v[:,None]
    def items(pop):
        aa,bb=[read(pop,tag)for tag in (pa,pb)]
        assert aa.shape==bb.shape
        return aa,bb
    sp,su=items('side')
    wp,wu=items('weld')
    P=np.r_[sp.ravel(),wp.ravel()]
    U=np.r_[su.ravel(),wu.ravel()]
    scale=P.max()
    assert scale>0. and U.max()>0.
    pos={int(P.argmax())}
    for x in (0.,.1,.25,.4,.5,.55,.6,.65,.75,.9,.95,.975,.99,.999,.999999):
        pos.add(int((U/(1.-x*P/scale)).argmax()))
    sample=np.array(sorted(pos))
    data=[]
    for name,curve,anchor,y,idx in [('side',cv[key],-180.,sp,sample[sample<sp.size]),(view.split('_')[0],cv['weld'],0. if wp.shape[1]==1 else -60.,wp,sample[sample>=sp.size]-sp.size)]:
        if not idx.size:continue
        station,col=np.unravel_index(idx,y.shape)
        az=anchor+.5*col
        ch=[mats[q,name]for q in ab]
        m,n=reference(ch,curve,station,az)
        rawp=sp if name=='side' else wp
        rawu=su if name=='side' else wu
        for r,arc in [(m,rawp),(n,rawu)]:
            assert np.all(r[0]<=arc[station,col]*(1.+1.e-10)) and np.all(r[1]>=arc[station,col]*(1.-1.e-10))
        data.extend(dict(group=name,index=int(i)+1,angle=t,p=x,u=y)for i,t,x,y in zip(station,az,m[0],n[0]))
    return data

def vertices(peak,witness):
    stop=Fraction(1,1)/Fraction(float(peak))
    lines=[(1/Fraction(float(d['u'])),Fraction(float(d['p']))/Fraction(float(d['u'])))for d in witness if float(d['u'])>0.]
    points={Fraction(0),stop}
    for (a,b),(f,g)in itertools.combinations(lines,2):
        if b!=g:
            z=(a-f)/(b-g)
            if 0<z<stop:points.add(z)
    records=[]
    for x in sorted(points):
        y=min(a-b*x for a,b in lines)
        assert y>=0
        if x==0 or x==stop or sum(a-b*x==y for a,b in lines)>=2:records.append((x,y))
    return records

def envelope(section,points):
    t=np.array([[float(x),float(y)]for x,y in points])
    vals=t@section
    k=vals.argmax(0)
    y=np.nextafter(vals.max(0)*(1.+1.e-12),np.inf)
    assert np.all(np.isfinite(y))
    return y,k

def calculate(inp,rates,dest,depth=7):
    dest.mkdir(exist_ok=True,parents=True)
    cfg=json.loads((inp/'competition/config.json').read_bytes())
    cv=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())
    names=cfg['old']
    mats={}
    per=[]
    boxes={}
    for q in names:
        rec=dict(np.load(inp/'histories'/(q+'.npz')))
        for key in ['main','side','DNV','IIW']:mats[q,key]=coeff(rec,key,True)
        for law in cfg['choices']:
            key='main_'+law
            lo,hi,d=levels(mats[q,'main'],cv[key],depth)
            pt=load(q,key,rates).max(2).ravel()
            assert (lo<=pt*(1.+1.e-8)).all() and (hi>=pt*(1.-1.e-8)).all()
            boxes[q,law]=(lo,hi)
            per.extend(dict(field=q,bolt=law,section=j+1,peakLo=x,peakHi=y,peakSample=z,levels=d)for j,(x,y,z)in enumerate(zip(lo,hi,pt)))
            print(q,law,d,float(hi.max()),flush=True)
        table(dest/'exclusion_peaks.csv',per)
    cases=[];lines=[];pieces=[];sites=[]
    for i,j in cfg['pairs']:
        if i==j:continue
        a,b=names[i-1],names[j-1]
        for law in cfg['choices']:
            p0,p1=boxes[a,law]
            u0,u1=boxes[b,law]
            peaks=np.array([p1,u1])
            for view in cfg['welds']:
                desc=dict(old=a,future=b,bolt=law,weld=view)
                w=anchors(mats,rates,(a,b),'side_'+law,view,cv)
                w.append(dict(group='main',index=int(u0.argmax())+1,angle='',p=0.,u=u0.max()))
                lines.extend(dict(**desc,**r)for r in w)
                peak=max(p0.max(),max(d['p']for d in w))
                pts=vertices(peak,w)
                pieces.extend(dict(**desc,k=k,n=float(x),cap=float(y))for k,(x,y)in enumerate(pts))
                Q,idp=envelope(peaks,pts)
                T,it=envelope(np.array([p1,u1/1.10]),pts)
                T=np.where(u1>0.,T,0.)
                ten=T.reshape(24,10).max(1)
                Q=np.where(u1>0.,Q,0.)
                z=Q.reshape(24,10).max(1)
                for s in range(24):
                    k=s*10+int(Q[s*10:s*10+10].argmax())
                    vertex=idp[k]
                    sites.append(dict(**desc,site=s+1,section=k+1,certificate=z[s],thresholdBound=ten[s],demand=p1[k],rate=u1[k],vertex=vertex,n=float(pts[vertex][0]),cap=float(pts[vertex][1]),noRate=int(not u1[s*10:s*10+10].any())))
                order=np.argsort(-z,kind='stable')
                r,h=order[:2]
                cases.append(dict(**desc,ageMax=float(pts[-1][0]),eligible=int(np.sum(z>1.)),candidate=int(r+1)if z[r]>1. else 0,first=int(r+1),firstBound=z[r],second=int(h+1),secondBound=z[h],thresholdBound=ten.max(),thresholdCount=int(np.sum(ten>1.)),margin=1.-z[h]))
        print(a,b,max(v['secondBound']for v in cases if v['old']==a and v['future']==b),flush=True)
    for name,raw in [('exclusion_witnesses',lines),('exclusion_vertices',pieces),('exclusion_cases',cases),('exclusion_bolts',sites)]:table(dest/(name+'.csv'),raw)
    verify(dest)

def verify(dest):
    data=rows(dest/'exclusion_cases.csv')
    assert len(data)==96
    anchors=rows(dest/'exclusion_witnesses.csv')
    edges=rows(dest/'exclusion_vertices.csv')
    sites=rows(dest/'exclusion_bolts.csv')
    assert len(sites)==2304
    per=rows(dest/'exclusion_peaks.csv')
    assert len(per)==5040
    def key(r):return r['old'],r['future'],r['bolt'],r['weld']
    results={}
    for r in data:
        a,b,law,d=key(r)
        marks=[v for v in anchors if key(v)==key(r)]
        x=[v for v in edges if key(v)==key(r)]
        rows_j=[v for v in sites if key(v)==key(r)]
        assert len(rows_j)==24 and len(x)>=2
        def vector(tag,field):
            return np.array([float(v[field])for v in per if v['field']==tag and v['bolt']==law])
        p=vector(a,'peakHi')
        u=vector(b,'peakHi')
        mx=max(vector(a,'peakLo').max(),max(float(v['p'])for v in marks))
        assert abs(float(x[-1]['n'])*mx-1.)<=1.e-14
        t=np.linspace(0.,1./mx,301)
        u0,p0=np.array([[float(v['u']),float(v['p'])]for v in marks if float(v['u'])>0.]).T
        cap=np.min((1.-t[:,None]*p0)/u0,axis=1)
        z=(t[:,None]*p+cap[:,None]*u).max(0)
        k=[float(v['certificate'])for v in rows_j]
        assert np.all(np.where(u>0.,z,0.).reshape(24,10).max(1)<=np.array(k)+1.e-10)
        assert sorted(k)[-2]==float(r['secondBound'])and sorted(k)[-1]==float(r['firstBound'])
        assert np.sum(np.array(k)>1.)==int(r['eligible'])
        limit=np.array([float(v['thresholdBound'])for v in rows_j])
        actual=(t[:,None]*p+cap[:,None]*u/1.10).max(0)
        assert np.all(np.where(u>0.,actual,0.).reshape(24,10).max(1)<=limit+1.e-10)
        assert limit.max()==float(r['thresholdBound'])
        assert sum(limit>1.)==int(r['thresholdCount']) and np.all(limit<=np.array(k)+1.e-13)
        results.setdefault((a,b),set()).update(i+1 for i,y in enumerate(k)if y>1.)
    print('Surviving candidates',results,flush=True)
if __name__=='__main__':calculate(*[Path(x)for x in sys.argv[1:4]],*[int(x)for x in sys.argv[4:]])
