from pathlib import Path
import json,sys,itertools,math
import numpy as np
from response import rows
from window_selection import load_records
from range_enclosure import half_ranges
from recover import table,cycles

def least_variation(y,d):
    lo=y[0]-d*.5
    hi=y[0]+d*.5
    total=np.zeros(len(lo))
    for x in y[1:]:
        a,b=x-d*.5,x+d*.5
        total+=np.maximum(0,a-hi)+np.maximum(0,lo-b)
        lo=np.minimum(np.maximum(a,lo),b)
        hi=np.maximum(np.minimum(b,hi),a)
    return total

def envelope(c):
    assert c['cutoff_MPa']==0 and c['slopes']==[3,5]
    a,b=c['log10A']
    t=c['lower_range_MPa'][0]
    return max(10.**(-b),10.**(-a)/t**2)

def moments(y):
    r=half_ranges(y)
    assert np.allclose(r.sum(axis=0),np.abs(np.diff(y,axis=0)).sum(axis=0),rtol=3.e-12,atol=1.e-11)
    out=np.ones((len(y.T),6))
    out[:,0]=len(y)-1
    for j in range(1,6):
        out[:,j]=math.comb(5,j)*np.sum(r**j,axis=0)
    return out

def cost(polys,k,e):
    x=2.*np.asarray(e).reshape(-1,1)+1.e-9
    total=polys[:,:,0]
    for j in range(1,6):
        total=total*x+polys[:,:,j]
    return (.5+5.e-11)*k*total.max(axis=1)

def tests(curves):
    y=np.array(list(itertools.product(range(4),repeat=8)),float).T
    r=half_ranges(y)
    for d in np.arange(0.,3.1,.25):
        assert np.array_equal(least_variation(y,d),np.maximum(0,r-d).sum(axis=0))
    rng=np.random.default_rng(61304)
    n0=0
    for n in [6,16,81,173]:
        a=rng.normal(size=(n,512))
        b=rng.normal(size=a.shape)
        for h in (a+b,a-b):
            hr=half_ranges(h)
            for d in (.25,.6,1.,2.,5.,10.):
                assert np.allclose(least_variation(h,d),np.maximum(0,hr-d).sum(axis=0),rtol=2.e-13,atol=2.e-13)
        a*=rng.uniform(.1,50.,a.shape[1])
        b*=rng.uniform(.01,30.,b.shape[1])
        eps=rng.uniform(.0,3.,a.shape[1])
        p=np.stack([moments(a+b),moments(a-b)],axis=1)
        for i,s in enumerate([a+b,a-b]):
            v=np.sum((half_ranges(s)+2.*eps+1.e-9)**5,axis=0)
            assert np.allclose(cost(p[:,i:i+1],1.,eps),(.5+5.e-11)*v,rtol=2.e-13)
        for j in range(5):
            u,v=rng.uniform(-1.,1.,(2,a.shape[1]))
            h=a*u+b*v+rng.choice([-1.,1.],size=a.shape)*eps
            deltas=cycles(h,curves)
            for i,c in enumerate(curves):
                assert (deltas[i]<=cost(p,envelope(c),eps)).all()
            n0+=len(h.T)*len(curves)
    print('Variation identity',len(r.T),'Perturbed spectra',n0,flush=True)

def powers(inp,folder,dest):
    cat,raw=load_records(inp/'loading/inputs')
    err=rows(folder/'record_error.csv')
    parts={}
    for r in err:
        for j,c in enumerate(cat):
            if c['dlc']!=r['dlc']:continue
            for sign in (1,-1) if r['model']=='paired' else (1,):
                parts.setdefault(len(raw[j]),[]).append((j,sign,r))
    out=[]
    for m,pool in sorted(parts.items()):
        print('Samples',m,'Spectra',len(pool),flush=True)
        for a in range(0,len(pool),900):
            p=pool[a:a+900]
            y=np.zeros((1+m,len(p)))
            for col,(j,sign,r) in enumerate(p):
                v=raw[j]
                y[1:,col]=float(r['slopeQ'])*v[:,1]/(-33700.)+sign*float(r['slopeT_MNm'])*v[:,2]*.001
            ps=moments(y)
            for (j,sign,r),poly in zip(p,ps):
                out.append(dict(case=r['case'],member=cat[j]['member'],dlc=r['dlc'],model=r['model'],group=r['group'],sign=sign,**{'m'+str(i):v/math.comb(5,i) for i,v in enumerate(poly)}))
    table(dest/'spectrum_powers.csv',out)
    return out

def summaries(dest,rules,folder,out):
    order=['member','model','group']
    key=lambda r:tuple(r[k]for k in order)
    lookup={(key(r),int(r['sign'])):[float(r['m'+str(i)])*math.comb(5,i) for i in range(6)] for r in out}
    assert len(lookup)==len(out)
    cap=rows(folder/'record_capacities.csv')
    polys=np.array([[lookup[(key(r),s if r['model']=='paired' else 1)] for s in (1,-1)] for r in cap])
    c=lambda g:rules['main_W3'if g in ('04','other')else 'side_W3' if g=='side'else 'weld']
    k=np.array([envelope(c(r['group']))for r in cap])
    value=lambda name:np.array([float(r[name])for r in cap])
    e=value('errorMPa')
    h=value('innerMPa')
    b=value('reserve')
    assert (e>0).all()and (b>0).all()
    lo=np.zeros_like(e);hi=np.full_like(e,1.e3)
    assert (cost(polys,k,hi)>b).all()
    for i in range(53):
        mid=(lo+hi)*.5
        check=cost(polys,k,mid)<b
        lo=np.where(check,mid,lo)
        hi=np.where(check,hi,mid)
    assert ((lo==0)|(cost(polys,k,lo)<b)).all()
    assert (cost(polys,k,hi)>=b).all()
    margin=np.maximum(value('allowedByVariationMPa'),lo)
    changes={'observed':(e,'atObserved'),'noError':(0.,'noError'),'twice':(2.*e,'doubleError'),'inner':(h,'innerBound')}
    vals={}
    for label,(err,col) in changes.items():
        z=cost(polys,k,err)/b
        u=np.minimum(z,value(col)/b)
        vals[label+'Only']=z
        vals[label]=u
        if label!='noError':
            assert ((u<1)==(margin>err)).all()
    entries=[];index={}
    for i,r in enumerate(cap):
        row=dict(case=r['case'],member=r['member'],dlc=r['dlc'],model=r['model'],group=r['group'],n=int(r['n']),steps=int(r['steps']),coefficient=k[i],errorMPa=e[i],innerMPa=h[i],spectralMPa=lo[i],variationMPa=float(r['allowedByVariationMPa']),allowedMPa=margin[i],factor=margin[i]/e[i],**{lab:v[i]for lab,v in vals.items()})
        entries.append(row)
        index[key(r)+(r['n'],)]=row
    assert len(index)==len(entries)
    table(dest/'spectrum_groups.csv',entries)
    joints=[]
    for t in rows(folder/'record_indicators.csv'):
        subgroup=[index[(t['member'],t['model'],g,t['n'])]for g in ['04','other','side',t['view']]]
        limiting=min(subgroup,key=lambda j:j['factor'])
        v={lab:max(g[lab] for g in subgroup) for lab in vals}
        assert v['observed']<=float(t['observedRatio'])+1.e-12
        assert (v['observed']<1)==(limiting['factor']>1)
        assert (v['twice']<1)==(limiting['factor']>2)
        joints.append(dict(case=t['case'],member=t['member'],dlc=t['dlc'],model=t['model'],view=t['view'],n=int(t['n']),steps=int(t['steps']),binding=limiting['group'],factor=limiting['factor'],allowedMPa=min(g['allowedMPa']for g in subgroup),**v))
    table(dest/'spectrum_limits.csv',joints)
    print('Groups',len(entries),'Joint limits',len(joints),flush=True)

def main(inp,*directions):
    rules=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())
    tests([rules[g]for g in ('weld','side_W3','main_W3')])
    if directions:
        folder=Path(directions[0])
        dest=Path(directions[1])if len(directions)>1 else folder
        dest.mkdir(parents=True,exist_ok=True)
        out=powers(inp,folder,dest)
        summaries(dest,rules,folder,out)

def scalar_four(y):
    x=y[np.r_[True,y[:-1]!=y[1:]]]
    if len(x)<2:return np.zeros(1)
    d=np.sign(np.diff(x))
    s=x[np.r_[True,d[:-1]!=d[1:],True]]
    stack=[];out=[]
    for z in s.tolist():
        stack.append(z)
        while len(stack)>=4:
            a,b,c,d=stack[-4:]
            small=abs(b-c)
            if small>min(abs(a-b),abs(c-d)):break
            out.extend((small,small))
            del stack[-3:-1]
    out.extend(abs(a-b) for a,b in zip(stack,stack[1:]))
    return np.array(out)

def verify(inp,location):
    err=rows(location/'record_error.csv')
    readings={(r['dlc'],r['model'],r['group']):r for r in err}
    cat,raw=load_records(inp/'loading/inputs')
    histories={q['member']:v for q,v in zip(cat,raw)}
    recheck=rows(location/'spectrum_powers.csv')
    nrec=sum(t['dlc'] in {r['dlc']for r in err} for t in cat)
    assert len(recheck)==15*nrec
    signatures={}
    for e in recheck:
        v=histories[e['member']]
        q=readings[e['dlc'],e['model'],e['group']]
        x=-v[:,1]/33700.*float(q['slopeQ'])
        x+=int(e['sign'])*float(q['slopeT_MNm'])*(v[:,2]/1000.)
        r=scalar_four(np.r_[0.,x])
        assert len(r)<=len(v) and int(float(e['m0']))==len(v)
        assert np.allclose([float(e['m'+str(i)]) for i in range(1,6)],[np.sum(r**i)for i in range(1,6)],rtol=2.e-10,atol=1.e-16)
        signatures.setdefault((e['model'],e['member'],e['group']),[]).append([float(e['m'+str(i)])for i in range(6)])
    detail=rows(location/'spectrum_groups.csv')
    assert len(detail)==nrec*30
    caps=rows(location/'record_capacities.csv')
    assert len(detail)==len(caps)
    for row,c in zip(detail,caps):
        assert all(c[k]==row[k]for k in ['model','member','group','n'])
        h=signatures[row['model'],row['member'],row['group']]
        assert len(h)==(1 if row['model']=='bending'else 2)
        def direct(e):
            return (1.+1.e-10)*.5*float(row['coefficient'])*max(math.fsum(math.comb(5,i)*v*(2*e+1.e-9)**(5-i)for i,v in enumerate(a))for a in h)/float(c['reserve'])
        for label,e,baseline in [('noError',0.,'noError'),('observed',float(c['errorMPa']),'atObserved'),('twice',2.*float(c['errorMPa']),'doubleError'),('inner',float(c['innerMPa']),'innerBound')]:
            plain=direct(e)
            assert math.isclose(plain,float(row[label+'Only']),rel_tol=1.e-10)
            assert math.isclose(min(plain,float(c[baseline])/float(c['reserve'])),float(row[label]),rel_tol=1.e-10)
        t=float(row['spectralMPa'])
        assert (t==0. and direct(0.)>=1.-1.e-10)or abs(direct(t)-1.)<1.e-8
    print('Four-point spectrum checks',len(recheck),'Group comparisons',len(detail),flush=True)

if __name__=='__main__':main(Path(sys.argv[1]),*sys.argv[2:])
