from pathlib import Path
import math,sys,json
import numpy as np
from recover import table
from response import rows
from range_enclosure import search,joint_bounds
from paths import section_labels
from probe_fields import paired
from evidence import rain,project
def check_increments(times,span):
    from fractions import Fraction as F
    assert np.all(np.isfinite(times)) and np.all(np.diff(np.r_[0.,times])>0.) and times[-1]==1.
    limit=F(1,8*int(abs(span)))
    last=F(0)
    feasible=F(0)
    for value in times:
        t=float(value)
        if np.float32(t).item()==t:
            left,right=[(F(t)+F(float(np.nextafter(np.float32(t),np.float32(s)))))/2 for s in (0.,2.)]
        else:
            left,right=F(t)-F(1,2**46),F(t)+F(1,2**46)
        if t==1.:
            left=right=F(1)
        feasible=min(right,feasible+limit)
        assert left>=last and feasible>=left
        last=right
    assert feasible==1

def load_block(source):
    original=np.load(source/'histories/W225.npz')
    with np.load(source/'response/coupledPrior.npz')as r:
        a=r['step']
        names=['ML001_P05','ML002_M05','ML003_P05']
        assert list(dict.fromkeys(a.tolist()))==names
        q=0.
        for k,v in zip(names,[5.,-5.,5.]):
            i=a==k
            t=r['time'][i]
            assert abs(t[-1]-1.)<1.e-10
            assert np.array_equal(r['increment'][i],np.arange(len(t))+1)
            check_increments(t,v-q)
            q=v
        k=np.flatnonzero(a==names[0])[-1]
        out={name:r[name][k:]for name in ('beam','DNV')}
        out['DNV_thickness']=original['DNV_thickness']
        assert all(np.isfinite(out[v]).all()for v in out)
        assert out['beam'].shape[1:]==(960,3) and out['DNV'].shape[1:]==(1396,3)
    return out

def projected_checks(source,block,group,tag):
    v,label=paired(source,tag)
    v[0]=block
    ids=section_labels(source,label)
    laws=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())
    errors=[]
    for t in group:
        if t['low']==0.:continue
        name=t['group']
        pop='main' if name in ('04','other')else ('side' if name=='side' else 'DNV')
        k=ids[pop].index(t['sample'])
        law=laws[pop+'_W3' if pop!='DNV' else 'weld']
        thick=block['DNV_thickness'][k]if pop=='DNV' else None
        p,h,a,r=[project(x,pop,k,None,t['angle'],thick)for x in v]
        assert a[-1]==r[0]
        prior,hold,first,after=[rain(x,law)for x in (p,h,np.r_[h[0],a,r[1:]],r)]
        n=t['n']
        key=t['key']
        if key=='prior':ans=1./prior
        if key=='Hend':ans=(1.-hold)/prior
        if key=='Rend':ans=(1.-first)/prior
        if key=='H':ans=(1.-n*prior)/hold
        if key=='R':ans=1.+(1.-n*prior-first)/after
        err=max(t['low']-ans,ans-t['high'],0.)/max(1.,ans)
        errors.append(err)
        assert err<5.e-10,(t,ans)
    print('Independent point values',len(errors),max(errors),flush=True)

def summarize(block,joint,bands,a,b):
    summarised=[]
    for view in ('normal','sector'):
        table0={r['n']:r for r in joint if r['view']==view}
        d=table0[0.]
        for key,L,U in [('prior',a,b)]:
            assert L<=d[key+'Hi'] and U>=d[key+'Lo']
        for (basis,n),(u,v) in bands.items():
            res=dict(view=view,scale=basis,ref=n,ageLo=u,ageHi=v,states=len(block['beam']),
                     priorLo=d['priorLo'],priorHi=d['priorHi'],HendLo=d['HendLo'],HendHi=d['HendHi'],RendLo=d['RendLo'],RendHi=d['RendHi'],
                     thresholdPpmLo=(1.-d['RendHi']/d['priorLo'])*1.e6,thresholdPpmHi=(1.-d['RendLo']/d['priorHi'])*1.e6)
            for act in ('H','R','C','V'):
                low,hi=table0[v][act+'Lo'],table0[u][act+'Hi']
                assert 0.<=low<=hi
                res[act+'Lo']=low
                res[act+'Hi']=hi
            for i,j in ('RH','CH','CR','CV'):
                valid=all(res[k+'Lo']>=1. for k in (i,j))
                res[i+j+'Lo']=res[i+'Lo']/res[j+'Hi']if valid else None
                res[i+j+'Hi']=res[i+'Hi']/res[j+'Lo']if valid else None
            summarised.append(res)
    return summarised

def compare(source,bounds,output,tag,block):
    base=[r for r in rows(bounds/'full_joint.csv')if r['mode']=='fixed']
    assert len(set(r['priorLo']for r in base))==1
    s0,s1=[float(base[0]['prior'+k])for k in ('Lo','Hi')]
    groups=['04','other','side','normal','sector']
    at=search(source,tag,['04'],19,extra=[0],alternative=block)
    row,=[r for r in at if r['key']=='prior']
    a,b=row['low'],row['high']
    targets=(44000,44519,44520,44521,44522,44523,44524)
    bands={}
    for n in targets:
        bands['absolute',n]=(n,n)
        bands['fraction',n]=(n*a/s1-1.e-9,n*b/s0+1.e-9)
    rounded=[r for r in rows(bounds/'full_joint.csv')if r['mode']=='quantized']
    p0=min(float(r['priorLo'])for r in rounded)
    p1=max(float(r['priorHi'])for r in rounded)
    assert p0<=s0<=s1<=p1 and math.floor(a)==math.floor(b)
    for n in targets:
        bands['fractionRounded',n]=(n*a/p1-1.e-9,n*b/p0+1.e-9)
    for n in range(math.floor(a)-6,math.floor(a)+1):
        bands['integer',n]=(n,n)
    ages=sorted(set([0.]+[x for lo,hi in bands.values()for x in (lo,hi)]))
    details=search(source,tag,groups,19,extra=ages,alternative=block)
    assert min(r['low'] for r in details if r['key']=='prior' and r['group']!='04')>b
    projected_checks(source,block,details,tag)
    joint=joint_bounds(details,('fixed',))
    summarised=summarize(block,joint,bands,a,b)
    tests={k:v for k,v in bands.items() if (k[0]=='integer' or (k[0] in ('absolute','fractionRounded') and k[1] in [44520,44521]))}
    sample=sorted({0.}|{t for s in tests.values()for t in s})
    pert=search(source,tag,groups,11,extra=sample,alternative=block,state_error=.01)
    projected_checks(source,block,pert,tag)
    joint1=joint_bounds(pert,('fixed',))
    uncertain=summarize(block,joint1,tests,a,b)
    output.mkdir(exist_ok=True,parents=True)
    table(output/'prior_comparison.csv',[r for r in summarised if r['scale'] in ('absolute','fraction')])
    table(output/'prior_scales.csv',[r for r in summarised if r['scale'] in ('integer','fractionRounded')])
    table(output/'prior_capacity.csv',details)
    table(output/'prior_global.csv',joint)
    table(output/'prior_perturbation.csv',[dict(errorMPa=.01,**r)for r in uncertain])
    table(output/'prior_stress_bounds.csv',pert)

def verify(folder):
    data=rows(folder/'prior_comparison.csv')
    extra=rows(folder/'prior_scales.csv')
    assert len(data)==len(extra)==28
    for a in extra:
        if a['scale']=='fractionRounded':
            q,=[v for v in data if v['ref']==a['ref'] and v['view']==a['view']and v['scale']=='fraction']
            assert float(a['ageLo'])<=float(q['ageLo'])<=float(q['ageHi'])<=float(a['ageHi'])
            for arm in 'HRVC':
                assert float(a[arm+'Lo'])<=float(q[arm+'Lo'])*(1.+1.e-11) and float(q[arm+'Hi'])<=float(a[arm+'Hi'])*(1.+1.e-11)
        else:
            assert int(a['ref'])==int(a['ageLo'])==int(a['ageHi']) and a['scale']=='integer'
    data+=extra
    changes=rows(folder/'prior_perturbation.csv')
    assert len(changes)==22
    for r in changes:
        source,=[a for a in data if (a['view'],a['scale'],a['ref'])==(r['view'],r['scale'],r['ref'])]
        for a in 'HRCV':
            assert float(r[a+'Lo'])<=float(source[a+'Lo'])*(1.+1.e-9) and float(r[a+'Hi'])*(1.+1.e-9)>=float(source[a+'Hi'])
    data+=changes
    caps=rows(folder/'prior_capacity.csv')
    assert len(set(v['group']for v in caps))==5
    assert all(float(v['high'])>=float(v['low'])for v in caps)
    for r in data:
        for key in ('RH','CH','CR','CV'):
            if not r[key+'Lo']:continue
            u,v=key
            assert float(r[key+'Lo'])==float(r[u+'Lo'])/float(r[v+'Hi'])
            assert float(r[key+'Hi'])==float(r[u+'Hi'])/float(r[v+'Lo'])
            assert float(r[key+'Hi'])>=float(r[key+'Lo'])>0
    print('Verified paired capacities',len(caps),flush=True)
if __name__=='__main__':
    source,bounds,out=map(Path,sys.argv[1:])
    compare(source,bounds,out,'coupled',load_block(source))
    verify(out)
