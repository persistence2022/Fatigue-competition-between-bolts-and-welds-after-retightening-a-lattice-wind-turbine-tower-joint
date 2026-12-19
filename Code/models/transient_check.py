from pathlib import Path
import sys, json
import numpy as np
import pandas as pd
from paths import firstrecord,section_labels
from response import index,rows
from evidence import project,rain
def verify(base,dest,tags):
    prior=dict(np.load(base/'histories/W225.npz'))
    laws=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    sites=section_labels(base,index(base)[2])
    allrows=rows(dest/'transient_details.csv')
    joint=rows(dest/'transient_joints.csv')
    assert len(joint)==len(tags)*12 and len(allrows)==len(tags)*90
    assert set(q['case']for q in allrows)==set(tags)
    bound=0.;small=0.
    for case in tags:
        values={}
        choices={}
        ds={a:firstrecord(base,case+a) for a in 'HR'}
        for mode in ('hold','total','lock'):
            a='H'if mode=='hold'else'R'
            v=ds[a];start=v['starts']['locked' if mode=='lock'else 'complete']
            for s in allrows:
                if s['case']!=case or s['arm']!=mode:continue
                grp,point,n=s['group'],s['point'],int(s['n'])
                pop='DNV' if grp in ['normal','sector']else 'side' if grp=='side'else 'main'
                law=laws['weld' if pop=='DNV'else pop+'_W3']
                j=sites[pop].index(point)
                thick=prior['DNV_thickness'][j] if pop=='DNV'else None
                phi=float(s['coordinate'])
                def history(k):return project(k,pop,j,0,phi,thick)
                p=rain(history(prior),law)
                val=rain(history(v)[start:],law)/(1.-n*p)
                lo=float(s['low']);hi=float(s['high'])
                assert lo<=val<=hi,(case,n,mode,grp,point,phi,lo,val,hi)
                values[mode,grp,n]=val
                choices[mode,grp,n]=point
                bound=max(bound,(hi-lo)/val)
        for line in joint:
            if line['case']!=case:continue
            n=int(line['n'])
            p={}
            for mode in ('hold','total','lock'):
                target={g:values[mode,g,n]for g in ['M04','other','side',line['view']]}
                p[mode]=max(target.values())
                assert float(line[mode+'Lo'])<=p[mode]<=float(line[mode+'Hi'])
                assert max(target,key=target.get) in line[mode+'Group'].split()
            r=p['lock']/p['hold']
            gap=max(0.,float(line['pairedLow'])-r,r-float(line['pairedHigh']))
            small=max(small,gap)
            assert gap<2.e-7,(case,n,r,gap)
    print('Transient response',len(allrows),len(joint),bound,small,flush=True)
if __name__=='__main__':verify(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
