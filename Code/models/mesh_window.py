from pathlib import Path
import sys,json,math
import numpy as np
from recover import table
from response import rows
from probe_fields import paired
from range_enclosure import search
from prior_comparison import load_block
from paths import section_labels
from evidence import project,rain

def extend(base,tag):
    prefix='coupled' if tag=='coupled' else ''
    rec={k:dict(np.load(base/'response'/(prefix+'D2'+k+'.npz')))for k in 'HR'}
    for case,r in rec.items():
        assert list(dict.fromkeys(r['step'].tolist()))==['PATH_%02d'%j for j in range(1,18)]
        assert (abs(r['time']-1.)<1.e-10).sum()==17
        old=np.load(base/'response'/('D2'+case+'.npz'))
        assert set(r['step'])==set(old['step'])
    def apply(v,names):
        for name in ('beam','DNV'):
            v[1][name]=np.concatenate((v[1][name][:1],rec['H'][name]))
            v[3][name]=np.concatenate((v[2][name][-1:],rec['R'][name]))
    return apply

def point_checks(base,tag,prior,calc,merge):
    laws=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    src,names=paired(base,tag)
    src[0]=prior
    merge(src,names)
    ids=section_labels(base,names)
    test=0
    for t in calc:
        pop='main' if t['group'] in ('04','other') else ('side' if t['group']=='side'else 'DNV')
        k=ids[pop].index(t['sample'])
        law=laws[pop+'_W3'] if pop!='DNV' else laws['weld']
        th=prior['DNV_thickness'][k] if pop=='DNV' else None
        p,h,a,r=[project(v,pop,k,None,float(t['angle']),th)for v in src]
        assert a[-1]==r[0]
        used=0. if t['key']=='prior' else rain(h,law) if t['key']=='Hend' else rain(np.r_[h[0],a,r[1:]],law)
        life=(1.-used)/rain(p,law)
        low,high=map(float,(t['low'],t['high']))
        assert max(low-life,life-high,0.)/life<5.e-10,(t,life)
        test+=1
    return test

def verify(base,out):
    tests=0
    rows1=rows(out/'mesh_window_locations.csv')
    for tag,prior in [('full','reference'),('coupled','reference'),('coupled','matched')]:
        data=[r for r in rows1 if r['mesh']==tag and r['history']==prior]
        if not data:continue
        block=dict(np.load(base/'histories/W225.npz')) if prior=='reference' else load_block(base)
        tests+=point_checks(base,tag,block,data,extend(base,tag))
        assert len(data)==15
    print('Scalar histories for DLC 2.4a',tests,flush=True)
    return tests

def calculate(base,out,pairs):
    summary=[];detail=[]
    groups=['04','other','side','normal','sector']
    for tag,prior in pairs:
        alt=load_block(base)if prior=='matched'else None
        vals=search(base,tag,groups,19,extra=[],alternative=alt,fault=extend(base,tag))
        preset=dict(dlc='dlc2.4a',mesh=tag,history=prior)
        detail.extend(dict(**preset,**r)for r in vals if r['mode']=='fixed')
        for mode in (['fixed','quantized']if alt is None else ['fixed']):
            for view in ('normal','sector'):
                sub=[r for r in vals if r['group'] in groups[:3]+[view]and r['mode']==('fixed'if r['group']==view else mode)]
                def edges(key):
                    a=[r for r in sub if r['key']==key]
                    assert len(a)==4
                    x=min(r['low']for r in a);y=min(r['high']for r in a)
                    return x,y,' '.join(r['group'] for r in a if r['low']<=y)
                a,b,n=edges('prior')
                p,q,h=edges('Hend')
                u,v,r=edges('Rend')
                assert p<=q<=b+1.e-5 and u<=v<=b+1.e-5
                lo=p-v;hi=q-u
                summary.append(dict(**preset,mode=mode,view=view,priorLo=a,priorHi=b,HLo=p,HHi=q,RLo=u,RHi=v,
                                    lossLo=lo,lossHi=hi,lossLoPPM=1.e6*lo/(b if lo>=0 else a),
                                    lossHiPPM=1.e6*hi/(a if hi>=0 else b),priorGroup=n,Hgroup=h,Rgroup=r))
                print(tag,prior,mode,view,lo,hi,h,r,flush=True)
    out.mkdir(exist_ok=True,parents=True)
    table(out/'mesh_window_locations.csv',detail)
    table(out/'mesh_window_summary.csv',summary)
    assert verify(base,out)==15*len(pairs)

if __name__=='__main__':
    calculate(Path(sys.argv[1]),Path(sys.argv[2]),[('full','reference'),('coupled','reference'),('coupled','matched')])
