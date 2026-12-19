from pathlib import Path
import numpy as np
import sys,json,itertools
from range_enclosure import periodic_series,half_ranges
from probe_fields import paired,pathdata,rows,table
def verify_multiset(a,b):
    y=np.vstack([a,b])
    h=half_ranges(y)
    z=half_ranges(periodic_series(b))
    for i in (1,2,3,6):
        combined=half_ranges(np.vstack([y]+[b]*i))
        expected=np.vstack([h]+[z]*i)
        assert np.array_equal(np.sort(combined,axis=0),np.sort(expected,axis=0))
    return y
def exact():
    z=np.asarray(list(itertools.product(range(4),repeat=8)),dtype=float).T
    for i in (1,3,4,6):verify_multiset(z[:i],z[i:])
    print('History partitions',4*z.shape[1],flush=True)
def run(base,out,*variants):
    exact()
    out.mkdir(exist_ok=True,parents=True)
    data=[]
    rng=np.random.default_rng(13815)
    for v in variants:
        X,_=paired(base,v)
        for pop,n in [('main',240),('side',720),('DNV',1396)]:
            az=[-141.4157,57.097,0.,-60.,60.] if pop!='DNV' else [0.,-60.,60.,-10.,10.]
            angles=np.r_[az,rng.uniform(-60. if pop=='DNV' else -180.,60. if pop=='DNV' else 180.,5)]
            for k in range(0,n,140):
                h,a,r=pathdata(X,pop,np.arange(k,min(k+140,n)),angles)
                for arm,p,q in [('H',h[:1],h),('R',a,r)]:
                    y=verify_multiset(p,q)
                    if k==0:data.append(dict(case=v,part=pop,action=arm,sections=n,orientations=len(angles),
                        statesPerCycle=len(q),comparisons=n*len(angles)*4))
    table(out/'cyclic_ranges.csv',data)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),*sys.argv[3:])
