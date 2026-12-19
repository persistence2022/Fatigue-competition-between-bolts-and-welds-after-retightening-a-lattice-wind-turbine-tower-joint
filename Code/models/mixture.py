from pathlib import Path
import sys,json,math
from functools import lru_cache
import numpy as np
from range_enclosure import bound,coefficients,quantization
from paths import section_labels,firstrecord
from response import index,rows
from recover import table
from probe_fields import paired
from evidence import project,rain
eta=2.e-10
groups=('M04','main')
primary=['D'+str(k)for k in range(1,8)]
extra=['D1c','D1d','D4x','coupledD2','slipD2']
def angles(f,law,ids,periodic,depth=15):
    half=2.5
    I=np.repeat(ids,72)
    z=np.tile(np.arange(-177.5,180.,5.),len(ids))
    lo=0.;hi=np.inf
    for k in range(depth+1):
        q=np.empty((2,len(I)))
        for j in range(0,len(I),1800):
            w=slice(j,j+1800)
            q[:,w]=bound(f,I[w],z[w],half,law,None,closed=periodic)[0]
        best=q[0].argmax()
        if q[0,best]>lo:
            i,a=I[best],z[best]
            lo=q[0,best]
        hi=min(hi,q[1].max())
        assert hi>=lo and lo>0.
        live=q[1]>=lo
        if k==depth or hi-lo<=1.e-7*lo or live.sum()>20000:break
        half*=.5
        I=np.repeat(I[live],2)
        z=(z[live,None]+np.array([-half,half])).ravel()
    return dict(section=int(i+1),angle=float(a),lower=float(lo*(1.-eta)),upper=float(hi*(1.+eta)),depth=k)
def block_paths(source,name):
    if name not in ('coupledD2','slipD2'):
        h,r=[firstrecord(source,name+t)for t in 'HR']
    else:
        prior,h0,a,r0=paired(source,name[:-2])[0]
        def extend(t):
            step=dict(np.load(source/('response/'+name+t+'.npz')))
            start=np.flatnonzero(step['step']=='PATH_01')[-1]
            m={}
            for key in ('beam','DNV'):
                seq=[h0[key][:1]]
                if t=='R':seq.append(a[key])
                m[key]=np.concatenate(seq+[step[key]])
            q=len(m['beam'])-len(step['beam'])
            m['starts']=dict(window=q+start,locked=q-1)
            return m
        h=extend('H')
        r=extend('R')
    for start in ('window','cyclic','ramp','total'):
        for t,q in [('H',h),('R',r)]:
            if start=='total'and t=='H':continue
            j=0 if start=='total'else q['starts']['locked'if start=='ramp'else 'window']
            yield t,start,{k:q[k][j:]for k in ('beam','DNV')}
def circle_lower(q,th,law,periodic):
    i=np.arange(len(th));a=np.zeros_like(i,dtype=float)
    t=coefficients(q['DNV'],'DNV',th)
    v=bound(t,i,a,0.,law,None,closed=periodic)[0,0]*(1.-eta)
    return v
def rotate(y):
    k=int(y.argmax())
    return np.r_[y[k:],y[:k+1]]
def make(source,name,law,th):
    out={};samples={};terms={};records=[]
    for t,scope,q in block_paths(source,name):
        key=name,t,scope
        out[key]={}
        periodic=scope=='cyclic'
        f=coefficients(q['beam'][:,:240],'main',None)
        for g in groups:
            ids=np.arange(30,40) if g=='M04'else np.arange(240)
            v=angles(f,law['main_W3'],ids,periodic)
            y=project(q,'main',v['section']-1,0,v['angle'],None)
            val=rain(rotate(y)if periodic else y,law['main_W3'])
            assert v['lower']<=val<=v['upper']
            records.append(dict(case=name,arm=t,scope=scope,group=g,states=len(y),atPoint=val,**v))
            out[key][g]=v['upper']
        samples[key]=circle_lower(q,th,law['weld'],periodic)
        terms[key]=q
    return out,samples,terms,records
def calculate(source,dest,*cases):
    dest.mkdir(exist_ok=True,parents=True)
    prior=dict(np.load(source/'histories/W225.npz'))
    th=prior['DNV_thickness']
    law=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())
    names=section_labels(source,index(source)[2])['DNV']
    assert len(names)==len(th)
    allp=primary+extra if not cases else list(cases)
    main={};weld={};traces={};records=[]
    for k in allp:
        p,q,u,w=make(source,k,law,th)
        main.update(p);weld.update(q);traces.update(u);records.extend(w)
        print(k,len(records),flush=True)
        table(dest/'mixture_blocks.csv',records)
    return main,weld,traces,prior,law,names
def factors(main,weld,keys,g):
    m=np.array([main[key][g] for key in keys])
    v=np.stack([weld[key] for key in keys])
    with np.errstate(divide='ignore'):
        relative=m[:,None]/v
    c=relative.max(0).argmin()
    return int(c),float(relative[:,c].max()*(1.+eta)),relative[:,c],float(m.max())
def suite(source,enc,dest,*cases):
    main,weld,traces,prior,law,names=calculate(source,dest,*cases)
    th=prior['DNV_thickness']
    wh=circle_lower(prior,th,law['weld'],False)
    floors=rows(enc/'full_populations.csv')
    priorUpper={g:max((1.+eta)/float(r['low'])for r in floors if r['mode']=='quantized'and r['key']=='prior' and (g=='main'and r['group']in ['04','other']or g=='M04'and r['group']=='04')) for g in groups}
    assert priorUpper['M04']==priorUpper['main']
    @lru_cache(maxsize=None)
    def at(q,c):
        t=traces[q] if q else prior
        y=project(t,'DNV',c,0,0.,th[c])
        v=rain(rotate(y)if q and q[2]=='cyclic'else y,law['weld'])
        assert v>=(weld[q][c]if q else wh[c])
        return v
    comparisons=[];witnesses=[]
    current=list(cases)if cases else primary+extra
    assert current[:len(primary)]==primary
    for pop in ['seven']+[tag for tag in current if tag not in primary]+(['combined']if len(current)>len(primary)else []):
        subset=primary if pop=='seven'else current if pop=='combined'else primary+[pop]
        def keep(k,z,allowed):
            return k[0]in subset and k[1]in allowed and ((k[2]!='total')if z=='any'else k[2]==z)
        for scope in ('window','cyclic','ramp','any'):
            for allowed in ('H','HR'):
                keys=[key for key in main if keep(key,scope,allowed)]
                for g in groups:
                    common=dict(suite=pop,scope=scope,arms=allowed,group=g)
                    k,r,R,peak=factors(main,weld,keys,g)
                    winner=keys[int(R.argmax())]
                    charges=[q for q in main if q[0]in subset and (q[2]=='total' or q[1:] == ('H','ramp'))]
                    worst=max(charges,key=lambda q:main[q][g])
                    cap=main[worst][g]
                    rate=priorUpper[g];p=wh[k]
                    cost=(r+cap)*(1.+eta)
                    assert p>0. and rate>r*p
                    need=max(0.,(1.-cost)/(rate-r*p)*(1.-eta))
                    boundMain=min((1.-cap)/rate,need)
                    assert math.isclose(boundMain,need,rel_tol=5.e-10)
                    w0=at((),k)
                    labels=np.array([z.split('/')[0]for z in names])
                    v=np.stack([weld[q] for q in keys])
                    values=np.stack([main[q][g] for q in keys])
                    with np.errstate(divide='ignore'):
                        scores=(values[:,None]/v).max(0)*(1.+eta)
                    assert scores.argmin()==k
                    second=np.where(labels==labels[k],np.inf,scores).argmin()
                    v2=scores[second]
                    assert v2>=r and np.isfinite(v2)
                    comparisons.append(dict(**common,histories=len(keys),site=names[k],station=k+1,worst=winner[0],branch=winner[1],count=winner[2],factor=r,otherSite=names[second],otherFactor=v2,largestInitial=cap,initialCase=worst[0],initialArm=worst[1],combined=cost,rate=rate,witnessPrior=p,pointValue=w0,minimumPrior=need))
                    for m,q in enumerate(keys):
                        assert main[q][g]<=r*weld[q][k]
                        witnesses.append(dict(**common,site=names[k],case=q[0],arm=q[1],count=q[2],boltUpper=main[q][g],weldLower=weld[q][k],weldAtPoint=at(q,k),fraction=R[m]))
        print(pop,len(comparisons),len(witnesses),flush=True)
    table(dest/'mixture_limits.csv',comparisons)
    table(dest/'mixture_points.csv',witnesses)
    validate(dest)
def validate(folder):
    from fractions import Fraction as frac
    def f(t,k):return frac(float(t[k]))
    def key(t):return tuple(t[k] for k in ('suite','scope','arms','group'))
    c=rows(folder/'mixture_limits.csv')
    unique={key(t):t for t in c}
    checks={}
    for item in rows(folder/'mixture_points.csv'):
        uid=key(item)
        t=unique[uid]
        assert t['site']==item['site'] and f(item,'weldAtPoint')>=f(item,'weldLower')>0
        assert f(item,'boltUpper')<=f(t,'factor')*f(item,'weldLower')
        checks[uid]=checks.get(uid,0)+1
    for t in c:
        assert checks[key(t)]==int(t['histories'])
        assert f(t,'factor')+f(t,'largestInitial')<f(t,'combined')
        assert f(t,'witnessPrior')<=f(t,'pointValue')
        x=f(t,'minimumPrior')
        if x>0:
            assert x*f(t,'rate')+f(t,'factor')*(1-x*f(t,'witnessPrior'))+f(t,'largestInitial')<1
    print('Mixture inequalities',sum(checks.values()),flush=True)
if __name__=='__main__':suite(*map(Path,sys.argv[1:4]),*sys.argv[4:])
