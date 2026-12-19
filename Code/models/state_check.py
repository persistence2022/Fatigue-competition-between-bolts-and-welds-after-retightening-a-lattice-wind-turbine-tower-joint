from pathlib import Path
import math,json,sys
import numpy as np
from evidence import project,rain
from response import rows
from paths import section_labels
from probe_fields import paired

def verify(source,folder):
    laws=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())
    (p,h,op,r),keys=paired(source,'full')
    lo=section_labels(source,keys)
    rng=np.random.default_rng(144200)
    count=0
    cap=rows(folder/'state_error.csv')
    info=rows(folder/'state_groups.csv')
    assert len(cap)==11 and len(info)==90
    for z in cap:
        scope='both' if z['n']=='44521' else z['view']
        a=[q for q in info if q['direction']==scope and q['group'] in ['04','other','side',z['view']]and q['test']==z['test'] and q['limitMPa']==z['limitMPa']and q['n']==z['n']]
        assert len(a)==8
        for arm in 'HR':
            for k,u in [('low','Lo'),('high','Hi')]:
                assert min(float(q[k])for q in a if q['key']==arm)==float(z[arm+u])
        for k,u in [('Lo','Hi'),('Hi','Lo')]:
            value=float(z['R'+k])/float(z['H'+u])
            assert value==float(z['RH'+k])
            assert abs((value-1.)*1.e6-float(z['gain'+k+'PPM']))<1.e-7
    for q in info:
        name=q['group']
        arm=q['key']
        where=q['sample']
        pop='main'if name in ('04','other')else ('side' if name=='side'else 'DNV')
        k=lo[pop].index(where)
        ang=float(q['angle'])
        thickness=p['DNV_thickness'][k]if pop=='DNV' else None
        law=laws['weld' if pop=='DNV' else pop+'_W3']
        e=float(q['limitMPa']);n=int(q['n'])
        y=[project(x,pop,k,None,ang,thickness)for x in [p,h,op,r]]
        for trial in range(14):
            prior,hold,move,probe=[s.copy()for s in y]
            if trial and pop!='DNV':
                u=p['beam'][:,k+(240 if pop=='side'else 0)]
                base=12.095 if pop=='side' else 21.653
                error=.4999*abs(np.spacing(u.astype('f4')).astype(float))*rng.choice([-1.,1.],u.shape)
                assert np.array_equal((u+error).astype('f4'),u)
                t=math.radians(ang)
                prior+=(error[:,0]+4.*(error[:,1]*math.sin(t)-error[:,2]*math.cos(t))/base)/(math.pi*base*base)
            if q['test']=='limit':
                if trial:
                    for v in [hold,move,probe]:
                        v+=e*rng.choice([-1.,1.],len(v))
                    move[-1]=probe[0]
            else:
                if q['direction']=='normal'and where=='S59/590':peak=6
                elif q['direction']=='sector'and where=='TC1-18/0':peak=2
                else:peak=None
                if peak:
                    hold[peak]-=e;hold[8-peak]+=e
                    probe[peak]+=e;probe[8-peak]-=e
            surviving=1.-n*rain(prior,law)
            if arm=='H':x=surviving/rain(hold,law)
            else:x=1.+(surviving-rain(np.r_[hold[0],move,probe[1:]],law))/rain(probe,law)
            assert float(q['low'])*(1.-5.e-10)<=x<=float(q['high'])*(1.+5.e-10),(x,q)
            count+=1
    print('Scalar tests of bounded stress histories',count,flush=True)
if __name__=='__main__':verify(Path(sys.argv[1]),Path(sys.argv[2]))
