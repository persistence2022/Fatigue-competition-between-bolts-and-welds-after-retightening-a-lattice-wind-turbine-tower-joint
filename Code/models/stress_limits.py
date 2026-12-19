from pathlib import Path
import math,sys
from response import rows
from recover import table
def ratio(q,r,m,err):
    return (m+(q-m)/(1.+err)**5)/(m+(r-m)/(1.-err)**5)
def root(q,r,m=1):
    s=((q-m)/(r-m))**.2
    e=(s-1)/(s+1)
    assert -1<e<1 and abs(ratio(q,r,m,e)-1)<1.e-12
    return e
def stress_allowance(enclosed,folder,tags):
    results=[];limits=[]
    slopes=rows(folder/'slope_domain.csv')
    for label in tags:
        src='full' if label=='closed' else label
        w=[float(x['maxFraction'])for x in slopes if x['case']==src]
        assert len(w)==6 and max(w)*1.15<1.
        values=rows(enclosed/(label+'_joint.csv'))
        for t in values:
            if not t['RHLo']:continue
            a,b,c,d=[float(t[q]) for q in ('RLo','RHi','HLo','HHi')]
            l=root(a,d);r=root(b,c)
            assert r>=l
            data=dict(case=label,view=t['view'],mode=t['mode'],n=int(t['n']))
            benefit={}
            if b<c and float(t['CLo'])>d:
                assert a>1.
                low=(c-b)/(c-1.)
                high=(d-a)/(d-1.)
                assert 0.<low<=high<1.
                for rtime,htime,delta in [(b,c,low),(a,d,high)]:
                    u=0.;v=1.
                    for _ in range(80):
                        mid=.5*(u+v)
                        if (htime-1.)*(1.-mid)<rtime-1.:
                            v=mid
                        else:
                            u=mid
                    assert abs(delta-(u+v)*.5)<1.e-14
                benefit=dict(needLo=low,needHi=high,arrestLo=c-b,arrestHi=d-a)
            limits.append(dict(needLo=benefit.get('needLo',''),needHi=benefit.get('needHi',''),arrestLo=benefit.get('arrestLo',''),arrestHi=benefit.get('arrestHi',''),**data,loRootPPM=l*1.e6,hiRootPPM=r*1.e6,signMarginPPM=1.e6*max(l,-r,0.)))
            for ppm in [0,5,10,20,30,50,100,250,500,1000,5000,10000,25000,50000,100000]:
                e=ppm*1.e-6
                q0=ratio(a,d,1,e)
                q1=ratio(b,c,1,-e)
                assert q0<=q1 and (q0>1.)==(e<l) and (q1<1.)==(e<-r)
                results.append(dict(**data,errorPPM=ppm,lower=q0,upper=q1,classification=1 if q0>1. else -1 if q1<1. else 0))
    table(folder/'adverse_ranges.csv',results)
    table(folder/'stress_margin.csv',limits)
if __name__=='__main__':stress_allowance(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
