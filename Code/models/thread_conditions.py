from pathlib import Path
import sys,math,itertools,json
import numpy as np
from probe_fields import paired
from response import rows
from paths import section_labels
from recover import table
from range_enclosure import search,joint_bounds
from evidence import project,rain

def cross(source,output):
    output.mkdir(exist_ok=True,parents=True)
    result=[];raw=[];by={}
    for rule in ('W3','F1'):
        keys=['04','other','side']
        if rule=='W3':keys+=['normal','sector']
        by[rule]=search(source,'full',keys,19,extra=[0,44000,44521,44522],resistance=rule)
        for r in by[rule]:
            raw.append(dict(curve=rule if r['group'] not in ('normal','sector') else 'D',**r))
    for m,s in itertools.product(('W3','F1'),repeat=2):
        opt={'04':m,'other':m,'side':s,'normal':'W3','sector':'W3'}
        v=[q for k,w in by.items()for q in w if opt[q['group']]==k]
        for r in joint_bounds(v):
            row=dict(main=m,side=s,**r)
            def who(key,t):
                items=[u for u in v if u['n']==t and u['key']==key and u['group'] in ['04','other','side',r['view']]and
                       (u['mode']==r['mode'] or u['group']==r['view'])]
                assert len(items)==4
                ceiling=min(z['high']for z in items)
                keep=[k for k in items if k['low']<=ceiling]
                if ceiling==0.:return 'exhausted'
                return '|'.join(k['sample']for k in keep)
            for attr in ('prior','H','R'):row[attr+'Point']=who(attr,-1 if attr=='prior'else r['n'])
            result.append(row)
    table(output/'thread_joint.csv',result)
    table(output/'thread_populations.csv',raw)
    verify(source,output)

def verify(source,output):
    laws=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())
    v,keys=paired(source,'full')
    names=section_labels(source,keys)
    total=0
    for q in rows(output/'thread_populations.csv'):
        if q['mode']!='fixed' or float(q['low'])==0.:continue
        pop={'04':'main','other':'main','side':'side'}.get(q['group'],'DNV')
        k=names[pop].index(q['sample'])
        thick=v[0]['DNV_thickness'][k] if pop=='DNV'else None
        law=laws['weld'if pop=='DNV'else pop+'_'+q['curve']]
        p,h,a,r=[project(y,pop,k,None,float(q['angle']),thick)for y in v]
        ip,ih,ib,ir=[rain(z,law)for z in (p,h,np.r_[h[0],a,r[1:]],r)]
        d=1.-float(q['n'])*ip
        code=q['key']
        if code=='prior':u=1./ip
        if code=='Hend':u=(1.-ih)/ip
        if code=='Rend':u=(1.-ib)/ip
        if code=='H':u=d/ih
        if code=='R':u=1.+(d-ib)/ir
        assert float(q['low'])-abs(u)*1.e-9<=u<=float(q['high'])+abs(u)*1.e-9
        total+=1
    a=rows(output/'thread_joint.csv')
    assert len(a)==64
    if (output.parent/'actions/full_actions.csv').exists():
        for q in rows(output.parent/'actions/full_actions.csv'):
            if q['curve'] not in ('W3','F1')or q['n'] not in ('0','44000','44521','44522') or q['rule']!='finite' or float(q['local'])!=.0001:continue
            r,=[v for v in a if v['main']==v['side']==q['curve'] and v['n']==q['n']and v['view']==q['view'] and v['mode']=='fixed']
            for arm in ('H','R','C','V'):
                if q[arm]:assert float(r[arm+'Lo'])*(1.-1.e-9)<=float(q[arm])<=float(r[arm+'Hi'])*(1.+1.e-9)
                else:assert float(r[arm+'Hi'])<1
    print('Resistance comparison',len(a),total)
if __name__=='__main__':cross(Path(sys.argv[1]),Path(sys.argv[2]))
