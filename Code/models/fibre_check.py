import sys,math,json
from pathlib import Path
import numpy as np
from response import index,rows
from evidence import rain

def check(source,g,cases,vertices=None):
    curves=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())
    names=index(source)[2]
    k=names.index(['TC1-18',0])
    t=np.load(source/'histories/W225.npz')['DNV_thickness'][k]
    source=source/'response'
    table=rows(g/'fibre_paths.csv')
    summaries=rows(g/'fibre_components.csv')
    knots=rows(g/'vertices.csv'if vertices is None else vertices)
    count=0
    assert len(summaries)==6*len(cases) and set(cases)==set(r['case']for r in summaries)
    for tag in cases:
        z=[r for r in knots if r['case']==tag]
        coef=np.array([[0.,0.]]+[[-float(r['My_kNm'])/(200*168.5),float(r['Mz_kNm'])]for r in z])
        for arm,name,step in (('H','hold','HIST_03'),('R','retighten','LOCK')):
            with np.load(source/(name+'.npz'))as h,np.load(source/(tag+arm+'.npz'))as history:
                i=np.flatnonzero(h['step']==step)[-1]
                for p,a,group,field,j,fac,rad in [('M04/40',-141.4157,'main_W3','beam',39,1.,21.653),('S59/590',57.097,'side_W3','beam',240+589,1.,12.095),('TC1-18/0',-21.466,'weld','DNV',k,max(1.,t/25)**.2,0.)]:
                    y=[r for r in table if r['case']==tag and r['point']==p and r['arm']==arm]
                    count+=len(y)
                    x=np.vstack([h[field][i,j],history[field][:,j]])
                    phi=math.radians(a)
                    if rad:
                        w=np.array([1.,4.*math.sin(phi)/rad,-4.*math.cos(phi)/rad])/(math.pi*rad**2)
                    else:
                        w=np.array([.5*(1.+math.cos(2*phi)),.5*(1.-math.cos(2*phi)),math.sin(2*phi)])
                    scores=np.array([math.fsum(zi*wi for zi,wi in zip(q,w))for q in x])
                    v=np.array([[float(r[key])for key in ['firstMPa','secondMPa','thirdMPa','sumMPa']]for r in y])
                    assert len(x)==len(y) and np.max(abs((x-x[0])*w-v[:,:3]))<1.e-11
                    assert np.max(abs(scores-scores[0]-v[:,3]))<1.e-11
                    for t0,r in enumerate(y):
                        assert int(r['seq'])==t0 and int(r['knots'])==len(z)
                        if t0==0:continue
                        n=int(history['step'][t0-1].split('_')[1])
                        assert n==int(r['knot']) and abs(float(r['fraction'])-history['time'][t0-1])<1.e-11
                        moment=coef[n-1]+history['time'][t0-1]*(coef[n]-coef[n-1])
                        assert np.max(abs(moment-[float(r['q']),float(r['Mz_kNm'])]))<1.e-7
                    for scope,start in [('locked',0),('window',next(ti for ti,r in enumerate(y)if r['knot']=='1'and float(r['fraction'])==1.))]:
                        row,=[r for r in summaries if r['case']==tag and r['point']==p and r['scope']==scope]
                        span=np.ptp(scores[start:])
                        assert abs(span-float(row['range'+arm]))<2.e-11
                        for key,s in [('damage',scores[start:]),('half',[0.,span])]:
                            err=rain(fac*np.asarray(s),curves[group])/float(row[key+arm])-1.
                            assert abs(err)<5.e-10
                        assert abs(float(row['relative'])-float(row['damageR'])/float(row['damageH'])+1.)<2.e-12
                        assert abs(float(row['relative'])-float(row['halfChange'])-float(row['remaining']))<2.e-12
                        assert abs(math.fsum(float(row[y])for y in ('first','second','third','relocation'))-float(row['rangeChange']))<2.e-11
    assert count==len(table)
    print('Stress components, interpolation and paired ranges',len(summaries),count,flush=True)

def spans(g,names):
    m=rows(g/'azimuth_minimum.csv')
    u=rows(g/'azimuth_span.csv')
    assert len(m)==4*len(names) and len(u)==10*len(m)
    for case in names:
        for path in ('held','complete','adjustment','fromLock'):
            z=[r for r in u if r['case']==case and r['path']==path]
            r,=[r for r in m if r['case']==case and r['path']==path]
            assert set(int(x['section'])for x in z)==set(range(31,41))
            cap=min(float(x['minimumMPa'])for x in z)
            assert float(r['spanMPa'])==cap and abs(min(float(x['lowerMPa'])for x in z)-cap)<2.1e-8
            assert max(float(x['floorMPa'])-float(x['minimumMPa'])for x in z)<1.e-9
    print('Span minima at independent angles',len(u),flush=True)

if __name__=='__main__':
    check(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[4:],Path(sys.argv[3]))
