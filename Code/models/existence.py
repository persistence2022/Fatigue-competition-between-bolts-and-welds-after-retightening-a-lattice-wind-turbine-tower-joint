from pathlib import Path
import numpy as np
import json,sys
from phase import load
from recover import table
from response import rows
from exclusion import coeff,bounds

def external(channel,curve,halfspan,depth=7):
    count=channel[0][0].shape[1]
    n=max(1,round(2*halfspan/2.5))
    h=halfspan/n
    angles=np.tile(-halfspan+h+2.*h*np.arange(n),count)
    ix=np.repeat(np.arange(count),n)
    peak=0.
    cap=np.inf
    for j in range(depth+1):
        low,high=bounds(channel,ix,angles,h,curve)
        peak=max(peak,low.max())
        cap=min(cap,high.max())
        assert cap>=peak
        keep=high>peak
        if not halfspan or j==depth or not keep.any():break
        h*=.5
        ix=np.repeat(ix[keep],2)
        angles=(angles[keep,None]+np.array([-h,h])).ravel()
    return peak,cap

def external_rates(inp,grid,out):
    cfg=json.loads((inp/'competition/config.json').read_bytes())
    cv=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())
    values=[]
    for field in cfg['old']:
        a=dict(np.load(inp/'histories'/(field+'.npz')))
        for name in ['side_'+law for law in cfg['choices']]+['weld_'+w for w in cfg['welds']]:
            channel=name.split('_')[1] if name.startswith('weld')else 'side'
            c=coeff(a,channel,True)
            curve=cv['weld' if channel!='side' else name]
            span=180. if channel=='side' else 60. if name.endswith('_sector')else 0.
            lo,hi=external(c,curve,span)
            sample=load(field,name,grid).max()
            assert sample<=hi*(1+1.e-10)and sample>=lo*(1-1.e-4)
            values.append(dict(field=field,type=name,peakLo=lo,peakHi=hi,sample=sample))
        print('External peaks',field,flush=True)
    table(out/'exclusion_competitors.csv',values)

def prove(inp,rates,out):
    cv=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())
    data=rows(out/'exclusion_cases.csv')
    peaks=rows(out/'exclusion_peaks.csv')
    outside={(v['field'],v['type']):float(v['peakHi'])for v in rows(out/'exclusion_competitors.csv')}
    def section(field,law):
        return np.array([float(r['peakHi'])for r in peaks if r['field']==field and r['bolt']==law]).reshape(24,10)
    a0={}
    for field in {q[k] for q in data for k in ['old','future']}:
        a0[field]=coeff(dict(np.load(inp/'histories'/(field+'.npz'))),'main',True)
    results=[];proofs=[]
    for q in data:
        candidate=int(q['candidate'])
        a,b,law,view=(q[k]for k in ['old','future','bolt','weld'])
        desc=dict(old=a,future=b,bolt=law,weld=view)
        ruled=int(q['eligible'])==0
        ruled10=int(q['thresholdCount'])==0
        yes=strong=False
        if candidate:
            primary,secondary=(b,a) if b=='W225' else (a,b)
            index=candidate*10-1
            tag='main_'+law
            p0=load(primary,tag,rates)[candidate-1,-1]
            angle=-180.+.05*int(np.argmax(p0))
            def fixed(name):
                return bounds(a0[name],np.array([index]),np.array([angle]),0.,cv[tag])[0,0]
            x=int(np.floor(1./section(primary,law)[candidate-1,-1]))
            y=5000
            n,t=(x,y) if a==primary else (y,x)
            m=section(a,law)
            f=section(b,law)
            z=candidate-1
            before=n*m[z].max()
            after=t*f[z].max()
            rivals=np.delete(n*m+t*f,z,axis=0).max()
            def other(key):return n*outside[a,key]+t*outside[b,key]
            side=other('side_'+law)
            toe=other('weld_'+view)
            clearance=max(before,after,rivals,side,toe)
            p=fixed(a)
            u=fixed(b)
            prior=n*p
            late=t*u
            assert u>0. and prior<1.
            lo=late/(1.-prior)
            yes=(clearance<1.-1.e-10)and(prior+late>1.+1.e-10)
            strong=(clearance<1.-1.e-10)and(prior+late/1.10>1.+1.e-10)
            proofs.append(dict(**desc,site=candidate,section=index+1,angle=angle,n=n,t=t,pLo=p,uLo=u,before=before,after=after,main=rivals,side=side,toe=toe,ceiling=clearance,retainedLo=prior+late,thresholdLo=prior+late/1.10,ratioLo=lo))
        assert not (yes and ruled or strong and ruled10)
        results.append(dict(**desc,site=candidate,positive=int(yes)-int(ruled),aboveTen=int(strong)-int(ruled10)))
    table(out/'existence_witnesses.csv',proofs)
    table(out/'existence_cases.csv',results)
    validate(out)
    print('Unresolved',sum(r['positive']==0 for r in results),sum(r['aboveTen']==0 for r in results),flush=True)

def validate(out):
    tests=rows(out/'existence_cases.csv')
    bounds0=rows(out/'exclusion_cases.csv')
    witness=rows(out/'existence_witnesses.csv')
    fields=['old','future','bolt','weld']
    def key(q):return tuple(q[k]for k in fields)
    p={key(r):r for r in witness}
    assert len(tests)==96 and len(p)==len(witness)
    for t,y in zip(tests,bounds0):
        k=key(t)
        assert k==key(y) and int(t['site'])==int(y['candidate'])
        if t['positive']=='-1':assert float(y['firstBound'])<=1.
        if t['aboveTen']=='-1':assert float(y['thresholdBound'])<=1.
        if t['positive']!='1':continue
        v=p[k]
        assert all(float(v[x])<1. for x in ['before','after','main','side','toe'])
        f=int(v['n'])*float(v['pLo'])
        g=int(v['t'])*float(v['uLo'])
        assert f+g>1. and abs(g/(1.-f)/float(v['ratioLo'])-1.)<1.e-12
        if t['aboveTen']=='1':assert f+g/1.1>1.
        if k[0] in ['U','W45','W225']and k[1]in ['U','W45','W225']:
            w=p[k[1],k[0],k[2],k[3]]
            assert v['n']==w['t'] and v['t']==w['n'] and v['angle']==w['angle']
            assert abs(float(v['retainedLo'])-float(w['retainedLo']))<1.e-12
if __name__=='__main__':
    inp,grid,folder=map(Path,sys.argv[1:4])
    external_rates(inp,grid,folder)
    prove(inp,grid,folder)
