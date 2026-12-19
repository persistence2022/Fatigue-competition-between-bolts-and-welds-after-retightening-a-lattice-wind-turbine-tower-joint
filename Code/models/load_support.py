from pathlib import Path
import sys
from window_selection import load_records,columns,write
import numpy as np
def cross(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def hull(x):
    z=sorted(set(map(tuple,x)))
    def chain(y):
        p=[]
        for a in y:
            while len(p)>1 and cross(p[-2],p[-1],a)<=0:p.pop()
            p.append(a)
        return p[:-1]
    return np.array(chain(z)+chain(z[::-1]))
def inside(P,x):
    ok=np.ones(len(x),bool)
    for a,b in zip(P,np.roll(P,-1,axis=0)):
        ok&=cross(a,b,x.T)>=-1.e-10
    return ok
def analyse(inp,folder):
    cat,z=load_records(inp/'loading/inputs')
    selected=columns(folder/'record_selection.csv')
    path=columns(folder/'window_samples.csv')
    x=np.array([[float(r['q']),float(r['Mz_kNm'])*1.e-3] for r in path])
    labels=np.array([r['dlc'] for r in path])
    flags=np.array([bool(int(r['use17'])) for r in path])
    knots=x[flags];stages=[{'q':q,'torsion_MNm':m} for q,m in hull(knots)]
    hp=hull(knots)
    assert len(knots)==7*17 and len(x)==7*81 and inside(hp,knots).all() and inside(hp,np.zeros((1,2))).all()
    assert all(cross(a,b,c)>0 for a,b,c in zip(hp,np.roll(hp,-1,axis=0),np.roll(hp,-2,axis=0)))
    across=[];detail=[];cloud=[]
    for name in sorted(set(labels)):
        i=[j for j,r in enumerate(cat)if r['dlc']==name]
        chosen=next(t['key']for t in selected if t['dlc']==name and t['selected']=='1')
        item=next(j for j in i if cat[j]['key']==chosen)
        model=hull(x[(labels!=name)&flags])
        u=x[labels==name]
        v=x[(labels==name)&flags]
        samples=[]
        for j in i:
            y=z[j]
            n=int(round(4./np.median(np.diff(y[:,0]))))+1
            assert n==81
            tr=y[:,1:]/[-33700.,1000.]
            ok=inside(hp,tr)
            matrix=np.lib.stride_tricks.sliding_window_view(tr,n,axis=0)
            spans=np.ptp(matrix,axis=2)
            scale=np.ptp(tr,axis=0)
            score=np.sum(spans/scale,axis=1)
            k=np.argmax(score)
            cov=ok.mean()
            if item==j:
                assert np.allclose(tr[k:k+n],u,atol=1.e-12,rtol=0.)
            detail.append(dict(dlc=name,record=cat[j]['key'],selected=int(j==item),states=len(y),inside=int(ok.sum()),fraction=cov,
                               qSpan=scale[0],torsionSpan=scale[1],peak4sq=spans[:,0].max(),peak4sT=spans[:,1].max(),
                               scoreMax=score[k],windowQ=spans[k,0],windowT=spans[k,1],start=y[k,0]))
            samples.append((cov,score[k],scale[0],scale[1]))
        g=np.array(samples)
        target=g[i.index(item)]
        left=inside(model,v)
        for s,mask in enumerate(inside(model,u)):
            cloud.append(dict(dlc=name,observation=s+1,vertex=int(flags[labels==name][s]),q=u[s,0],torsion_MNm=u[s,1],coveredBySix=int(mask)))
        t=[r for r in detail if r['dlc']==name]
        across.append(dict(dlc=name,records=len(i),record=chosen,recordMean=g[:,0].mean(),minFraction=g[:,0].min(),medianFraction=np.median(g[:,0]),maxFraction=g[:,0].max(),
                           stateFraction=sum(r['inside']for r in t)/sum(r['states']for r in t),
                           insideSix17=int(left.sum()),insideSix81=int(inside(model,u).sum()),insideSeven81=int(inside(hp,u).sum()),
                           medoidScore=target[1],scoreMedian=np.median(g[:,1]),scoreRank=1+sum(g[:,1]<target[1]),spanQ=np.ptp(u[:,0])/target[2],spanT=np.ptp(u[:,1])/target[3]))
    assert len(detail)==342
    for file,z0 in [('hull',stages),('span_summary',across),('span_records',detail),('hull_samples',cloud)]:write(folder/(file+'.csv'),z0)
    print('Load states inside the joint hull',sum(t['inside']for t in detail),sum(t['states']for t in detail),np.mean([r['fraction']for r in detail]),flush=True)
if __name__=='__main__':analyse(Path(sys.argv[1]),Path(sys.argv[2]))
