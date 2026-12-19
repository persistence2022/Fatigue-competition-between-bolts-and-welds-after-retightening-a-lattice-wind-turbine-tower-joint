from pathlib import Path
import sys, json, math
import numpy as np
from paths import firstrecord,section_labels
from response import index,rows
from recover import table
from range_enclosure import half_ranges,increment

fixed=[('M04/40',-141.4157,'main'),('S59/590',57.097,'side'),('TC1-18/0',-21.466,'DNV')]

def split(signal,angle,pop):
    t=math.radians(angle)
    c,s=math.cos(t),math.sin(t)
    if pop=='DNV':return signal*np.array([c*c,s*s,2*c*s])
    r=21.653 if pop=='main' else 12.095
    return signal*np.array([1.,4.*s/r,-4.*c/r])/(math.pi*r*r)

def history(base,tag,arm):
    out=firstrecord(base,tag+arm)
    with np.load(base/'response'/(tag+arm+'.npz'))as o:
        key=[(int(q[5:]),round(float(t),12))for q,t in zip(o['step'],o['time'])]
    z=out['starts']['locked']
    assert len(key)+z+1==len(out['DNV']) and len(set(key))==len(key)
    return out,[(0,0.)]+key
def count(s,law,factor):
    v=half_ranges(s[:,None])[:,0]
    span=np.ptp(s)
    assert abs(v.max()-span)<1.e-9 and abs(v.sum()-abs(np.diff(s)).sum())<1.e-8
    q=.5*increment(factor*v,law)
    return math.fsum(q),q[int(v.argmax())],float(span)
def run(base,windows,out,*tags):
    laws=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    look=section_labels(base,index(base)[2])
    thickness=np.load(base/'histories/W225.npz')['DNV_thickness']
    result=[];records=[]
    for tag in tags:
        plans=[r for r in rows(windows)if r['case']==tag]
        assert len(plans) in [9,17,81]
        pair=[history(base,tag,a)for a in 'HR']
        for label,phi,pop in fixed:
            w=pop=='DNV'
            i=look[pop].index(label)
            law=laws['weld'if w else pop+'_W3']
            factor=max(1.,thickness[i]/25.)**.2 if w else 1.
            for key in ('locked','window'):
                desc=dict(case=tag,dlc=plans[0]['dlc'],knots=len(plans),point=label,angle=phi,scope=key)
                fields=[];times=[];summary=[]
                for (o,t),arm in zip(pair,['H','R']):
                    a=o['starts'][key]
                    series=o['DNV'][a:,i] if w else o['beam'][a:,i+(240 if pop=='side'else 0)]
                    arr=split(series-series[0],phi,pop)
                    fields.append(arr)
                    common=t[a-o['starts']['locked']:]
                    times.append(common)
                    sig=arr.sum(1)
                    summary.append(count(sig,law,factor))
                    if key=='locked':
                        for k,(j,x) in enumerate(common):
                            prior=plans[j-2]if j>1 else {}
                            later=plans[j-1]if j else {}
                            q,y=[(1.-x)*float(prior.get(v,0.))+x*float(later.get(v,0.)) for v in ('q','Mz_kNm')]
                            records.append(dict(**desc,arm=arm,seq=k,knot=j,fraction=x,q=q,Mz_kNm=y,
                                firstMPa=arr[k,0],secondMPa=arr[k,1],thirdMPa=arr[k,2],sumMPa=sig[k]))
                joint=sorted(set(times[0])&set(times[1]))
                assert len(joint)>=len(plans) and joint[0]==times[0][0] and joint[-1]==times[1][-1]
                samples=[fields[j][[times[j].index(k)for k in joint]] for j in (0,1)]
                hold,after=[v.sum(1)for v in samples]
                m=int(hold.argmax());l=int(hold.argmin())
                change=(samples[1][m]-samples[1][l])-(samples[0][m]-samples[0][l])
                (b,c,r),(u,v,z)=summary
                offset=(z-(after[m]-after[l]))-(r-(hold[m]-hold[l]))
                assert abs((z-r)-change.sum()-offset)<1.e-10
                k=int(after.argmax());h=int(after.argmin())
                result.append(dict(**desc,countH=len(times[0]),countR=len(times[1]),common=len(joint),
                    peakH=m,troughH=l,peakR=k,troughR=h,rangeH=r,rangeR=z,rangeChange=z-r,first=change[0],
                    second=change[1],third=change[2],relocation=offset,factor=factor,damageH=b,damageR=u,
                    halfH=c,halfR=v,relative=u/b-1.,halfChange=(v-c)/b,remaining=((u-v)-(b-c))/b))
        print(tag,len(result),len(records),flush=True)
    out.mkdir(exist_ok=True,parents=True)
    table(out/'fibre_components.csv',result);table(out/'fibre_paths.csv',records)
if __name__=='__main__':run(*[Path(v)for v in sys.argv[1:4]],*sys.argv[4:])
