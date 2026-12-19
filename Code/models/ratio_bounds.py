from pathlib import Path
import numpy as np
import sys,json,math
from probe_fields import paired
from paths import section_labels
from range_enclosure import bound,combine
from response import rows
from recover import cycles,stress,table

def single_example(source,folder,curve,age=44000):
    tag='single'
    table1=rows(folder/(tag+'_joint.csv'))
    y,=[r for r in table1 if int(r['n'])==age and r['mode']=='fixed' and r['view']=='normal']
    assert float(y['RHLo'])>1.
    v,names=paired(source,tag)
    a=240+589
    phi=57.097
    p,h,b,u=[q['beam'][:,a].astype('f8',copy=True)for q in v]
    assert np.array_equal(u[0],b[-1])
    def seq(w):return stress(w,'side',np.array([phi]))[:,0]
    def rate(w):return cycles(seq(w)[:,None],[curve])[0,0]
    prior=rate(p)
    fixed=rate(h)
    result=[]
    x=seq(u);i=int(x.argmax());j=int(x.argmin())
    assert i!=0 and j!=0
    assert np.array_equal(u,u.astype('f4'))
    for perturb in [0.,.005,.01,.015]:
        z=u.copy();z[i,0]+=perturb;z[j,0]-=perturb
        assert np.array_equal(z.astype('f4'),u)
        init=rate(np.concatenate((h[:1],b,z[1:])))
        future=rate(z)
        t=1.+(1.-age*prior-init)/future
        at=(1.-age*prior)/fixed
        upper=t/float(y['HLo'])
        result.append(dict(n=age,point='S59/590',angle=phi,peak=i,trough=j,forceEachN=perturb,
                           originalSpacingN=min(abs(float(np.spacing(np.float32(u[i,0])))),abs(float(np.spacing(np.float32(u[j,0]))))),
                           prior=prior,initial=init,rate=future,reference=at,candidate=t,pointGainPPM=(t/at-1)*1.e6,
                           nominalLoPPM=(float(y['RHLo'])-1.)*1.e6,nominalHiPPM=(float(y['RHHi'])-1.)*1.e6,
                           ratioUpperPPM=(upper-1.)*1.e6))
    assert result[2]['ratioUpperPPM']<-1.
    return result

def cohort(source,archive,curves,tag,view,age=44000,depth=19):
    name=tag
    priorTag='full' if tag=='closed' else tag
    v,wkeys=paired(source,priorTag)
    original=rows(archive/(tag+'_populations.csv'))
    q=rows(archive/(tag+'_joint.csv'))
    ref,=[r for r in q if int(r['n'])==age and r['mode']=='quantized' and r['view']==view]
    assert float(ref['HLo'])>1 and float(ref['RLo'])>1
    high=np.array([float(ref[arm+'Hi']) for arm in ('H','R')])
    possible=set()
    for arm in ('H','R'):
        possible.update(r['group'] for r in original if r['key']==arm and int(r['n'])==age and r['group']in ['04','other','side',view] and r['mode']==('quantized' if r['group'] not in ('normal','sector') else 'fixed') and float(r['low'])<=float(ref[arm+'Hi']))
    assert len(possible)==1 and possible<=set(('side','normal','sector')),(tag,view,possible)
    group,=possible
    pop='side' if group=='side' else 'DNV'
    curve=curves['side_W3' if pop=='side' else 'weld']
    for arm in ('H','R'):
        rivals=[float(r['low']) for r in original if r['key']==arm and int(r['n'])==age and r['group'] in ['04','other','side',view] and r['group']!=group and r['mode']==('quantized' if r['group'] not in ('normal','sector') else 'fixed')]
        assert len(rivals)==3 and min(rivals)>float(ref[arm+'Hi']),(tag,group,arm,rivals,ref)
    labels=section_labels(source,wkeys)[pop]
    grid=np.arange(-178.75,180,2.5) if pop=='side' else np.arange(-58.75,60,2.5)
    if group=='normal':grid=np.zeros(1);depth=0
    fields,noise=combine(v,pop)
    pts=np.repeat(np.arange(len(labels)),len(grid));az=np.tile(grid,len(labels))
    half=0. if group=='normal' else 1.25
    stages=[];answer=[]
    for level in range(depth+1):
        keep=np.zeros(len(pts),dtype=bool)
        cert=[]
        for ix in range(0,len(pts),5000):
            z=slice(ix,min(ix+5000,len(pts)))
            st=pts[z];ang=az[z]
            i0=int(pop=='side')
            p,h,b,u=[bound(a,st,ang,half,curve,noise if i==0 and i0 else None,closed=tag=='closed' and i==0)[i0 if i==0 else 0] for i,a in enumerate(fields)]
            with np.errstate(divide='ignore'):
                hl=(1.-age*p[1])/h[1]
                rl=1.+(1.-age*p[1]-b[1])/u[1]
            hm=hl<=high[0]*(1.+2.e-14)
            rm=rl<=high[1]*(1.+2.e-14)
            take=hm|rm;keep[z]=take
            if not np.any(take):continue
            if level<depth:continue
            denlo=1.-age*p[1,take]-h[1,take]
            denhi=1.-age*p[0,take]-h[0,take]
            assert np.all(denlo>0.) and np.all(u[0,take]>0.) and np.all(h[0,take]>0.)
            drop1=h[0,take]-b[1,take];drop2=h[1,take]-b[0,take]
            lo=h[0,take]/u[1,take]*(1.+drop1/np.where(drop1<0.,denlo,denhi))
            hi=h[1,take]/u[0,take]*(1.+drop2/np.where(drop2>0.,denlo,denhi))
            assert np.all(hi>=lo) and np.all(lo>0.)
            cert.append(np.column_stack([st[take],ang[take],lo,hi,hm[take],rm[take]]))
        stages.append(dict(case=name,view=view,n=age,level=level,halfWidth=half,evaluated=len(az),eligible=int(keep.sum())))
        assert keep.sum()
        if level==depth:break
        half*=.5
        az=(az[keep,None]+[-half,half]).ravel()
        pts=np.repeat(pts[keep],2)
    c=np.vstack(cert)
    hset=c[c[:,4]==1];rset=c[c[:,5]==1]
    assert len(hset)>0 and len(rset)>0
    dlo=rset[:,2].min()-2.e-13
    dhi=hset[:,3].max()+2.e-13
    assert dlo<=dhi
    lo=1.+(dlo-1.)*(1.-1./float(ref['HHi' if dlo<1 else 'HLo']))
    hi=1.+(dhi-1.)*(1.-1./float(ref['HHi' if dhi>1 else 'HLo']))
    lo=max(lo-2.e-14,float(ref['RHLo']));hi=min(hi+2.e-14,float(ref['RHHi']))
    def ppm(y):return (float(y)-1.)*1.e6
    def margin(y):return math.tanh(math.log(y)*.1)*1.e6
    data=dict(case=name,view=view,n=age,section=' '.join(labels[i] for i in sorted(set(c[:,0].astype(int)))),
              candidatesH=len(hset),candidatesR=len(rset),radius=half,angleLo=c[:,1].min()-half,angleHi=c[:,1].max()+half,
              separateLoPPM=ppm(ref['RHLo']),separateHiPPM=ppm(ref['RHHi']),pairedLoPPM=ppm(lo),pairedHiPPM=ppm(hi),
              ratioAfterFirstLo=dlo,ratioAfterFirstHi=dhi,errorLoPPM=margin(dlo),errorHiPPM=margin(dhi))
    assert hi>=lo and dlo<=dhi
    print(tag,view,len(c),data['section'],data['pairedLoPPM'],data['pairedHiPPM'],data['errorLoPPM'],data['errorHiPPM'],flush=True)
    return data,stages

def run(source,folder,out,tags):
    out.mkdir(exist_ok=True,parents=True)
    curves=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())
    example=single_example(source,folder,curves['side_W3'])
    print('Candidate upper',example[2]['ratioUpperPPM'],flush=True)
    table(out/'storage_example.csv',example)
    values=[];history=[]
    for tag in tags:
        for group in ('normal','sector'):
            v,z=cohort(source,folder,curves,tag,group)
            values.append(v);history+=z
    table(out/'joint_ratios.csv',values)
    table(out/'joint_search.csv',history)
if __name__=='__main__':run(*[Path(p)for p in sys.argv[1:4]],sys.argv[4:])
