from pathlib import Path
import math,sys,itertools
import numpy as np
from recover import table
from response import rows
from peak_test import ledgers
from range_enclosure import coefficients

def subdivision(signal,feasible):
    width=math.pi/180
    angles=(np.arange(180)+.5)*(2.*width)
    lower=float('inf')
    a,s,c=signal.T
    for depth in range(34):
        if len(angles)==0:break
        sn,co=np.sin(angles),np.cos(angles)
        z=a[:,None]+s[:,None]*sn+c[:,None]*co
        t=np.argmax(z,axis=0)
        v=np.argmin(z,axis=0)
        g=s[t]-s[v]
        h=c[t]-c[v]
        w=np.ptp(z,axis=0)
        assert min(w)+2.e-9>=feasible
        floor=w-width*np.abs(g*co-h*sn)-.5*(width**2)*np.hypot(g,h)-2.e-10
        keep=floor<feasible-2.e-8
        if not all(keep):lower=min(lower,float(min(floor[~keep])))
        width*=.5
        angles=angles[keep]
        angles=np.r_[angles-width,angles+width]
    assert len(angles)==0 and feasible-2.1e-8<=lower<=feasible+2.e-9
    return lower

def limits(signal):
    a,s,c=signal.T
    i,j=np.triu_indices(len(a),1)
    f,b,d=(signal[i]-signal[j]).T
    m=np.hypot(b,d)
    z=np.arctan2(b,d)
    pair=np.maximum(0.,np.abs(f)-m)
    k=int(pair.argmax())
    ix=(m>0)&(abs(f)<=m)
    u=np.arccos(np.clip(-f[ix]/m[ix],-1.,1.))
    th=np.unique(np.r_[0.,z[m>0],z[m>0]+math.pi,z[ix]-u,z[ix]+u])
    cap=float('inf')
    for start in range(0,len(th),512):
        v=th[start:start+512]
        x=a[:,None]+s[:,None]*np.sin(v)+c[:,None]*np.cos(v)
        span=np.ptp(x,axis=0)
        l=int(np.argmin(span))
        if span[l]<cap:
            theta=v[l]
            cap=span[l]
            first=int(np.argmin(x[:,l]))
            last=int(np.argmax(x[:,l]))
    grid=np.arange(14400)*math.pi/7200
    sig=a[:,None]+s[:,None]*np.sin(grid)+c[:,None]*np.cos(grid)
    v=np.ptp(sig,axis=0)
    check=v.min()
    L=m.max()
    assert max(pair[k],check-L*math.pi/14400)-2.e-10<=cap<=check+2.e-10
    return dict(states=len(a),lowerMPa=subdivision(signal,cap),floorMPa=pair[k],start=int(i[k]),finish=int(j[k]),minimumMPa=cap,angle=(math.degrees(theta)+180)%360-180,
                trough=first,peak=last,gridMPa=check,lipschitz=L,endMPa=max(0.,abs(a[-1]-a[0])-math.hypot(s[-1]-s[0],c[-1]-c[0])))

def evaluate(base,out,*cases):
    witness=[];summary=[]
    for tag in cases:
        H,R=ledgers(base,tag)
        n=R['starts']['locked']-1
        for name,x in [('adjustment',R['beam'][:n+1]),('complete',R['beam']),('fromLock',R['beam'][n+1:]),('held',H['beam'])]:
            items=[]
            for j in range(30,40):
                y=x[:,j]-x[0,j]
                s=np.stack(coefficients(y,'main',None)[:3],axis=1)
                items.append(dict(case=tag,path=name,section=j+1,**limits(s)))
            witness+=items
            p=min(items,key=lambda r:r['minimumMPa'])
            v=min(r['floorMPa']for r in items)
            e=min(r['endMPa']for r in items)
            summary.append(dict(case=tag,path=name,section=p['section'],angle=p['angle'],spanMPa=p['minimumMPa'],
                                floorMPa=v,endMPa=e,disparityMPa=p['minimumMPa']-v))
            if name=='adjustment':assert abs(p['minimumMPa']-e)<1.e-10
        print(tag,[(round(float(s['spanMPa']),8),round(float(s['disparityMPa']),9))for s in summary[-4:]],flush=True)
    out.mkdir(exist_ok=True,parents=True)
    table(out/'azimuth_span.csv',witness)
    table(out/'azimuth_minimum.csv',summary)
    a,=rows(base/'comparison/tensioning.csv')
    r,y,c=[float(a[k])for k in ('residualFraction','peakFraction','increaseOverFirst')]
    x=r/(1+c)
    assert 0.<x<r<y<1.
    table(out/'pull_comparison.csv',[dict(specimen=a['specimen'],first=x,second=r,peak=y,rise=y-x,net=r-x,ratio=(y-x)/(r-x))])

def tests():
    for y,r in [([[0,0,0],[1,0,0]],1.),([[0,0,0],[0,0,1]],0.),([[0,0,0],[0,1,0],[0,0,1],[0,-1,0],[0,0,-1]],math.sqrt(2.)),([[0,0,0],[2,1,1],[1,0,0]],1.),([[0,0,0],[0,0,0],[2,1,1]],2.-math.sqrt(2.))]:
        v=limits(np.array(y,dtype=float))
        assert abs(v['minimumMPa']-r)<1.e-12
    print('Minima for constant, crossing and stationary differences passed.')
if __name__=='__main__':
    tests()
    evaluate(*[Path(p) for p in sys.argv[1:3]],*sys.argv[3:])
