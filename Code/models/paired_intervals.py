from pathlib import Path
from fractions import Fraction
def down(x):
    return np.nextafter(x,-np.inf)
def up(x):
    return np.nextafter(x,np.inf)
def quotient(numer1,numer2,pmin,pmax,mask,left):
    adjust=down if left else up
    delta=adjust(numer1-numer2)
    use=pmax if left else pmin
    num=np.where(delta>=0,use,pmin if left else pmax)
    val=adjust(delta/num)
    idx=np.flatnonzero(mask)
    pick=idx[np.argmin(val[idx]) if left else np.argmax(val[idx])]
    exact=(Fraction(float(numer1[pick]))-Fraction(float(numer2[pick])))/Fraction(float(num[pick]))
    if left:assert Fraction(float(val[pick]))<=exact
    else:assert Fraction(float(val[pick]))>=exact
    return val[pick]
import sys,json,math
import numpy as np
from paths import firstrecord,selected
from recover import table
from response import rows
from range_enclosure import bound,coefficients,increment,quantization
def upper_rate(f,h):
    r=f['lower_range_MPa'][0]
    return (1.+5.e-13)*max(increment(h+1.e-8,f),r**3*10.**(-f['log10A'][0]) if h+1.e-8>=r else 0.,r**5*10.**(-f['log10A'][1]) if h+1.e-8>=r else 0.)
def coefficient_rows(base,tag):
    q=[firstrecord(base,tag+j)for j in ['H','R']]
    k=[(0,'complete','H'),(1,'complete','R'),(1,'locked','P'),(0,'window','wH'),(1,'window','wR')]
    data={arm:v['beam'][v['starts'][key]:,30:40] for idx,key,arm in k for v in [q[idx]]}
    assert all((data[a][0]==data[b][0]).all()for a,b in [('H','R')])
    return data
def audit(base,allprior,windows,tags,depth=19):
    cs=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    f=cs['main_W3']
    a=np.load(base/'histories/W225.npz')['beam'][:,30:40]
    ph=coefficients(a,'main',None)
    noise=quantization(a,'main')
    rows0=rows(allprior/'full_populations.csv')
    witness=rows(windows/'window_populations.csv')
    lower={r['group']:float(r['low']) for r in rows0 if r['key']=='prior'}
    for r in rows0:
        if r['key']=='prior':lower[r['group']]=min(lower[r['group']],float(r['low']))
    labels=['H','R','P','wH','wR']
    pairs={'loss':(0,1),'opCost':(2,1),'postBenefit':(2,0),'windowBenefit':(4,3)}
    shots=[];results=[];slack=[];worst=[]
    for case in tags:
        inp=coefficient_rows(base,case)
        m=[coefficients(inp[k],'main',None) for k in labels]
        for group in ['other','side','sector','normal']:
            for arm in ['H','R']:
                v=firstrecord(base,case+arm)
                top=0.
                for r in witness:
                    if r['case']!=case or r['arm']!=arm or r['scope']!='complete' or r['group']=='04':continue
                    pop=r['group'] if r['group'] in ('side','normal','sector') else 'other'
                    if group!=pop:continue
                    top=max(top,float(r['rangeMPa']))
                if group in ('normal','sector'):
                    top*=np.maximum(1.,np.load(base/'histories/W225.npz')['DNV_thickness']/25.).max()**.2
                curve=cs['main_W3' if group=='other' else 'side_W3' if group=='side' else 'weld']
                cost=upper_rate(curve,top)*(len(v['beam'])-1)*.5
                limit=lower[group]*(1.-cost)
                assert limit>44525.0,(group,limit)
                slack.append(dict(case=case,group=group,arm=arm,states=len(v['beam']),rangeMaxAdjusted=top,priorFloor=lower[group],initialUpper=cost,limitFloor=limit))
        stations=np.repeat(np.arange(10),144)
        u=np.tile(np.arange(-178.75,180.,2.5),10)
        high=np.full((2,len(m)),np.inf)
        half=1.25
        for level in range(depth+1):
            p=bound(ph,stations,u,half,f,noise)
            b=np.stack([bound(c,stations,u,half,f,None)[0]for c in m])
            with np.errstate(divide='ignore'):
                lo=down(down(1.-b[:,1])[None,:,:]/p[:,1,None,:])
                hi=up(up(1.-b[:,0])[None,:,:]/p[:,0,None,:])
            assert np.all(hi>=lo) and np.all(b<1.)
            high=np.minimum(hi.min(2),high)
            feasible=lo<=high[:,:,None]
            keep=feasible.any((0,1))
            assert keep.sum()
            floors=np.maximum(np.minimum(lo.min(axis=2),high),0.)
            shots.append(dict(case=case,level=level,radius=half,cells=len(u),active=sum(keep),low=floors[0,1],high=high[0,1],uncertainLow=floors[1,1],uncertainHigh=high[1,1]))
            if level==depth:break
            half*=.5
            u=(u[keep,None]+np.array([-half,half])).ravel();stations=np.repeat(stations[keep],2)
        for k,mode in enumerate(['fixed','quantized']):
            for t,arm in enumerate(labels):
                candidates=feasible[k,t]
                assert np.any(candidates)
                ids=stations[candidates]
                tr=u[candidates]
                assert len(np.unique(ids))==1 and np.all(high[k]<44525)
                results.append(dict(case=case,mode=mode,arm=arm,lower=floors[k,t]-1.e-8,upper=high[k,t]+1.e-8,section=31+int(ids[0]),loAngle=tr.min()-half,hiAngle=tr.max()+half,
                                    minBudget=math.ceil(floors[k,t]-1.e-8)-1,maxBudget=math.ceil(high[k,t]+1.e-8)-1))
            for effect,(i,j) in pairs.items():
                assert np.all(p[k,0]>0.)
                left=quotient(b[j,0],b[i,1],p[k,0],p[k,1],feasible[k,i],True)
                right=quotient(b[j,1],b[i,0],p[k,0],p[k,1],feasible[k,j],False)
                assert left<=right
                worst.append(dict(case=case,mode=mode,effect=effect,jointLo=left,jointHi=right,bufferedLo=left-1.e-10,bufferedHi=right+1.e-10,independentLo=down(floors[k,i]-high[k,j]),independentHi=up(high[k,i]-floors[k,j])))
        print(case,high[0],feasible.sum(),flush=True)
    for stem,z in [('window_candidates',shots),('window_enclosures',results),('window_differences',worst),('window_competitors',slack)]:
        table(windows/(stem+'.csv'),z)
if __name__=='__main__':audit(*[Path(x)for x in sys.argv[1:4]],sys.argv[4:])
