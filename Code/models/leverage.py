from pathlib import Path
import math,sys,json
import numpy as np
from response import rows,applied
from paths import firstrecord
from window_selection import load_records
from recover import table

def isolate(inp,loads):
    catalog,raw=load_records(inp/'loading/inputs')
    knots=rows(loads/'vertices.csv')
    records=[];best=-1
    for label in sorted(set(p['dlc']for p in catalog)):
        x=np.array([[float(r['q']),float(r['Mz_kNm'])/1000.]for r in knots if r['dlc']!=label and len(r['case'])==2])
        assert x.shape==(102,2)and np.linalg.matrix_rank(x)==2
        r=np.linalg.qr(x,mode='r')
        a=np.linalg.inv(x.T@x)
        for k,(c,v) in enumerate(zip(catalog,raw)):
            if c['dlc']!=label:continue
            z=v[:,1:]/[-33700.,1000.]
            h=((z@a)*z).sum(axis=1)
            h2=np.sum((np.linalg.solve(r.T,z.T))**2,axis=0)
            assert np.allclose(h,h2,atol=1.e-14,rtol=1.e-12)
            ix=int(np.argmax(h))
            records.append(dict(dlc=label,member=c['member'],key=c['key'],sample=ix+1,q=z[ix,0],torsion_MNm=z[ix,1],maximum=h[ix],testKnots=int(np.sum(h>=h.max()))))
            if h[ix]>best:
                best=h[ix];location=(k,ix,h)
    table(loads/'leverage.csv',records)
    k,ix,h=location
    c=catalog[k]
    assert c['member'] not in {r['record'] for r in knots} and c['dlc']=='dlc2.4c'
    assert 40<=ix<len(h)-40
    y=raw[k][ix-40:ix+41];m=y[:,1:];t=y[:,0]
    scale=np.ptp(m,axis=0)
    fixed={0,80,40,*np.argmin(m,axis=0),*np.argmax(m,axis=0)}
    assert np.allclose(np.diff(t),.05,rtol=1.e-5)
    while True:
        order=sorted(fixed)
        error=(m-np.array([np.interp(t,t[order],v[order])for v in m.T]).T)/scale
        if len(fixed)==17:break
        fixed.add(int(np.argmax(np.linalg.norm(error,axis=1))))
    trace=[];vertices=[];last=np.zeros(2)
    for j,(ts,my,mz) in enumerate(y):
        q=-my/33700.
        trace.append(dict(dlc=c['dlc'],member=c['member'],frame=ix+j-39,time_s=ts,q=q,torsion_MNm=mz*.001,leverage=h[ix+j-40],kept=int(j in fixed),relativeMy=error[j,0],relativeMz=error[j,1]))
        if j in fixed:
            z=np.array([q,mz])
            parts=max(1,math.ceil(np.max(abs(z-last)/[.5,1000.])))
            vertices.append(dict(case='D4x',dlc=c['dlc'],vertex=len(vertices)+1,record=c['member'],time_s=ts,My_kNm=my,Mz_kNm=mz,q=q,substeps=parts))
            last=z
    assert len(vertices)==17 and trace[40]['leverage']==best
    table(loads/'leverage_window.csv',trace)
    table(loads/'all_vertices.csv',knots+vertices)
    print('Maximum leverage',best,c['member'],ix+1,trace[40]['torsion_MNm'],sum(v['substeps']for v in vertices),flush=True)

if __name__=='__main__':isolate(*[Path(t)for t in sys.argv[1:3]])
