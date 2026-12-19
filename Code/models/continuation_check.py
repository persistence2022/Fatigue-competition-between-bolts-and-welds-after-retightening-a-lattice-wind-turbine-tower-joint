from pathlib import Path
from fractions import Fraction
import sys,math,itertools
from response import rows

def validate(out,selected=None):
    from mixture import primary,extra
    q=0
    nominal={}
    for suffix in ('','_small','_large'):
        groups=rows(out/('continuation_groups'+suffix+'.csv'))
        summary=rows(out/('continuation'+suffix+'.csv'))
        assert len(groups)==len(summary)*5
        sets={r['case']for r in summary}
        if selected is None:
            expected=primary+(extra+['D2p1','D2p2','D2p3']if not suffix else ['D2p3','coupledD2','slipD2'])
            assert sets==set(expected)
        assert len(summary)==len(sets)*16
        index={}
        for r in groups:
            m=int(r['initial']);n=int(r['n'])
            assert m==(3 if r['case']=='D2p3' else 1)
            p,b,u=[Fraction(r[k])for k in ('samplePrior','sampleInitial','sampleRepeat')]
            t=m+(1-n*p-b)/u
            assert t>m
            assert math.isclose(float(t),float(r['sampleHorizon']),rel_tol=2.e-10)
            assert float(r['lo'])<=float(r['sampleHorizon'])<=float(r['hi'])*(1.+3.e-11)
            tag=(r['case'],r['count'],r['arm'],n,r['group'])
            assert tag not in index
            index[tag]=t
        for r in summary:
            n=int(r['n'])
            current={}
            for k in 'HRC':
                values=[index[r['case'],r['count'],'R' if k=='C' else k,0 if k=='C' and g=='M04'else n,g]for g in ['M04','other','side',r['view']]]
                current[k]=min(values)
                assert float(r[k+'lo'])<=float(current[k])<=float(r[k+'hi'])*(1.+3.e-11)
            assert current['C']>=current['R']
            for v in ('RH','CH','CR'):
                est=float(current[v[0]]/current[v[1]])
                u,w=[float(r[v+z])for z in ('lo','hi')]
                key=(r['case'],r['count'],n,r['view'],v)
                if not suffix:
                    assert key not in nominal
                    nominal[key]=est
                assert u<=w and u-2.e-11<=nominal[key]<=w+2.e-11,(key,nominal[key],u,w)
                q+=1
            assert int(r['sign'])==int(float(r['RHlo'])>1.)-int(float(r['RHhi'])<1.)
    print('Stored-point comparisons',q)
if __name__=='__main__':validate(Path(sys.argv[1]),sys.argv[2:]or None)
