from pathlib import Path
from fractions import Fraction
from functools import lru_cache
import json,sys
import numpy as np
from phase import load
from recover import table
from response import rows
from exclusion import vertices

def key(x):
    return x['old'],x['future'],x['bolt'],x['weld']

def dual(folder,out):
    entries=rows(folder/'exclusion_cases.csv')
    panels=rows(folder/'exclusion_witnesses.csv')
    levels=rows(folder/'exclusion_peaks.csv')
    boxes=rows(folder/'exclusion_bolts.csv')
    ratio=[]
    @lru_cache(maxsize=24)
    def peak(a,t,field):
        return [Fraction(float(r[field]))for r in levels if r['field']==a and r['bolt']==t]
    for r in entries:
        a,b,t,w=key(r)
        pa=peak(a,t,'peakHi');ub=peak(b,t,'peakHi')
        ref=[z for z in panels if key(z)==key(r)]
        ks=[z for z in boxes if key(z)==key(r)]
        largest=max(max(peak(a,t,'peakLo')),max(Fraction(float(v['p']))for v in ref))
        points=vertices(largest,ref)
        for j,z in enumerate(ks):
            sec=[k for k in range(j*10,j*10+10)if ub[k]>0]
            if not sec:continue
            for factor,field in [(Fraction(1),'certificate'),(Fraction(10,11),'thresholdBound')]:
                m=max(x*pa[i]+factor*y*ub[i] for x,y in points for i in sec)
                assert m<=Fraction(float(z[field]))
            if int(z['site'])==int(r['candidate'])and int(r['thresholdCount'])==0:
                assert max(x*pa[i] for x,y in points for i in sec)<1
                num,k,n=max((y*ub[i]/(1-x*pa[i]),i,x)for i in sec for x,y in points)
                cap=np.nextafter(float(num),np.inf)
                assert Fraction(float(cap))>=num and 1.<cap<1.10
                ratio.append(dict(old=a,future=b,bolt=t,weld=w,site=j+1,section=k+1,age=float(n),upper=cap))
    assert len(ratio)==8
    if out:table(out/'reciprocal_limits.csv',ratio)
    return ratio

def digital(grid,unit,records):
    for i in records:
        a,b,t,w=key(i)
        n=int(i['n']);h=int(i['t']);site=int(i['site'])
        q=np.array([np.inf,np.inf])
        for g in ['main_'+t,'side_'+t,'weld_'+w]:
            p,u=[load(f,g,grid,1,unit)for f in (a,b)]
            assert n*p.max()<1.
            def earlier(s,v):
                with np.errstate(divide='ignore',invalid='raise'):
                    return np.inf if not (v>0).any()else ((1.-n*s)/v).min()
            limit=earlier(p,u)
            q[0]=min(q[0],limit)
            if g.startswith('main'):
                p[site-1]=0.
                limit=earlier(p,u)
            q[1]=min(q[1],limit)
        assert q[0]<h<q[1] and q[1]/q[0]>=float(i['ratioLo'])
        yield dict(old=a,future=b,bolt=t,weld=w,step=unit/10000,site=site,blocks=n,duration=h,held=q[0],cleared=q[1],ratio=q[1]/q[0])

def check(src):
    trial=rows(src/'existence_witnesses.csv')
    assert len(trial)==32
    rec=rows(src/'reciprocal_limits.csv')
    rebuilt=dual(src,None)
    assert all(float(t['upper'])==float(v['upper']) and key(t)==key(v) for t,v in zip(rec,rebuilt))and len(rec)==8
    data=rows(src/'feasible_lives.csv')
    assert len(data)==64
    for m,n in zip(data[:32],data[32:]):
        assert key(m)==key(n)
        for x in [m,n]:
            assert float(x['held'])<float(x['duration'])<float(x['cleared'])
            assert float(x['cleared'])/float(x['held'])==float(x['ratio'])
            if key(x) in [key(y)for y in rec]:
                assert float(x['ratio'])<next(float(y['upper']) for y in rec if key(y)==key(x))
            else:assert float(x['ratio'])>1.10
    mr=max(abs(float(m['ratio'])/float(n['ratio'])-1.)for m,n in zip(data[:32],data[32:]))
    print('Witness grid change',mr,flush=True)
    cases=rows(src/'existence_cases.csv')
    assert sum(int(r['positive'])==1 for r in cases)==32 and sum(int(r['aboveTen'])==1 for r in cases)==24
    assert all(int(r['aboveTen'])!=0 and int(r['positive'])!=0 for r in cases)
    assert max(float(r['secondBound'])for r in rows(src/'exclusion_cases.csv'))<=1.
    for q in cases:
        a,b,_,_=key(q)
        if int(q['positive'])==1:assert int(q['site'])==(4 if 'W225'in (a,b)else 3)

def cuts(src):
    from exclusion import damage
    curves=json.loads((src/'intervention/kk_pair/sn/curves.json').read_bytes())
    trials=[]
    for k,r in curves.items():
        cut=r['cutoff_MPa']
        knee=r['lower_range_MPa'][0]
        x=np.array([0.,cut/2.,cut*.999,cut,cut*1.001,knee*.999,knee,knee*1.001,2.*knee])
        e=np.array([0.,1.e-10,.005,1.,10.,25.,80.])
        for d in e:
            y=damage(np.vstack([0*x,x]),d+np.zeros_like(x),r)
            for j,q in enumerate(x):
                samples=[max(0.,q-d),q,q+d]+[u for anchor in (cut,knee)for u in (anchor,np.nextafter(anchor,0.),np.nextafter(anchor,np.inf))if q-d<=u<=q+d]
                for w in samples:
                    ref=.5*(float(w)**(3 if w>=knee else 5))*10.**(-r['log10A'][0 if w>=knee else 1])if w>=cut else 0.
                    assert y[0,j]<=ref<=y[1,j]
                    trials.append(float(w))
    print('Curve and cutoff checks',len(trials),flush=True)

if __name__=='__main__':
    source,grid,dense,out=map(Path,sys.argv[1:])
    cuts(source)
    dual(out,out)
    records=rows(out/'existence_witnesses.csv')
    result=list(digital(grid,500,records))+list(digital(dense,250,records))
    table(out/'feasible_lives.csv',result)
    check(out)
