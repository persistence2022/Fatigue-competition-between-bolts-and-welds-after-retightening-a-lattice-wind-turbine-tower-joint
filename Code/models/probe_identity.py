from pathlib import Path
import json,math,sys
import numpy as np
from evidence import project,rain
from probe_fields import paired,rows,table
from range_enclosure import half_ranges,periodic_series

def ranges(a):
    return half_ranges(a[:,None])[:,0]

def decompose(base,events,out,tags):
    out.mkdir(exist_ok=True,parents=True)
    curves=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    detail=[];comparison=[]
    for tag in tags:
        hist,labels=paired(base,tag)
        items={(q['curve'],q['view'],int(q['n']),q['rule']):q for q in rows(events/(tag+'_actions.csv'))if float(q['local'])==1.e-4}
        for curve in ('W3','F1','EC3'):
            for view in ('normal','sector'):
                for n in (43500,44000,44520,44521):
                    a=items[curve,view,n,'finite']
                    b=items[curve,view,n,'replay']
                    for act in 'HRVC':
                        if not (a[act] and b[act]):continue
                        left,right=float(a[act]),float(b[act])
                        if not (left>1. and right>2. and np.isfinite(left+right)):continue
                        q=dict(case=tag,curve=curve,view=view,n=n,arm=act)
                        x=[]
                        for data in (a,b):
                            point=data[act+'_point']
                            name,j,za=point.rsplit('/',2)
                            if len(name)==3 and name[0] in 'MS' and name[1:].isdigit():
                                pop='main' if name[0]=='M' else 'side'
                                k=int(j)-1
                                law=curves[pop+'_'+curve]
                                thick=None
                            else:
                                pop='DNV'
                                k=labels.index([name,int(j)])
                                law=curves['weld']
                                thick=hist[0]['DNV_thickness'][k]
                            p,h,op,t=[project(v,pop,k,j,float(za),thick) for v in hist]
                            d=0. if act in 'VC' and name=='M04' else n*rain(p,law)
                            lead=h[:1] if act in 'HV' else np.r_[h[:1],op]
                            probe=h if act in 'HV' else t
                            combined=np.r_[lead,probe]
                            twice=np.r_[combined,probe]
                            cyclic=periodic_series(probe[:,None])[:,0]
                            one=rain(combined,law)
                            two=rain(twice,law)
                            u,c=rain(probe,law),rain(cyclic,law)
                            r0,r1,r2=ranges(combined),ranges(twice),ranges(cyclic)
                            assert np.array_equal(np.sort(r1),np.sort(np.r_[r0,r2]))
                            assert u>0. and c>0. and abs(one+c-two)<=5.e-13*max(two,1.e-40)
                            assert d+two<1.
                            beam=max(np.ptp(probe),1.e-12)
                            low=beam<law['lower_range_MPa'][0]
                            ratio=u/c
                            us=1.+(1.-d-one)/u
                            cs=2.+(1.-d-two)/c
                            same=abs((cs-1.)/(us-1.)-ratio)
                            assert same<1.e-8,(same,q)
                            assert abs((us if data is a else cs)/float(data[act])-1.)<1.e-6
                            x.append(ratio)
                            qr=ranges(probe)
                            vr=np.sort(qr[qr>0]/beam)[::-1]
                            sr=np.sort(r2[r2>0]/beam)[::-1]
                            detail.append(dict(**q,governor=data['rule'],point=point,rangeMPa=beam,belowKnee=int(low),cutoffMPa=law['cutoff_MPa'],
                                openCount=len(vr),closedCount=len(sr),second=vr[1]if len(vr)>1 else None,third=vr[2]if len(vr)>2 else None,
                                openRate=u,closedRate=c,isolatedOverCyclic=ratio,pointIdentityError=same,halfRangeCount=len(r1)))
                        r=(right-1.)/(left-1.)
                        assert x[1]-1.e-8<=r<=x[0]+1.e-8,(q,x,r)
                        comparison.append(dict(**q,finitePoint=a[act+'_point'],replayPoint=b[act+'_point'],extraRatio=r,rawRatio=right/left,ratioAtReplay=x[1],ratioAtFinite=x[0],idealOffset=r-17./32.))
    table(out/'repeat_witness.csv',detail)
    table(out/'repeat_horizons.csv',comparison)
    for tag in tags:
        y=[t for t in comparison if t['case']==tag and t['arm']=='R' and t['n']<=44000]
        print(tag,len(y),max(abs(t['idealOffset'])for t in y),min(t['rawRatio'] for t in y),max(t['rawRatio'] for t in y),flush=True)
if __name__=='__main__':decompose(*[Path(a)for a in sys.argv[1:4]],sys.argv[4:])
