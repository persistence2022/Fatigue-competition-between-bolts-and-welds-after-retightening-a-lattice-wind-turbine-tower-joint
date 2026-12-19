from pathlib import Path
import sys,math,json
import numpy as np
from probe_fields import rows,table,paired
from range_enclosure import coefficients,quantization,bound
def compare(source,dest):
    radius=21.653
    area=np.pi*radius**2
    mod=area*radius/4.
    ref=rows(source/'comparison/stud_ranges.csv')
    rows0=[]
    for record in ref:
        da=float(record['axial_range_N'])/area
        db=float(record['bending_range_Nmm'])/mod
        ra=float(record['axial_MPa'])
        rb=float(record['bending_MPa'])
        errA=da-ra
        errB=db-rb
        limitA=.5+1000./area
        limitB=.5+500./mod
        assert abs(errA)<limitA and abs(errB)<limitB
        rows0.append(dict(stud=record['stud'],stage=record['stage'],nominalAxial=da,nominalFlexural=db,residualAxial=errA,residualFlexural=errB,
                          toleranceAxial=limitA,toleranceFlexural=limitB,reportedRatio=rb/ra))
    assert len(rows0)==16 and len(set(r['stud'] for r in rows0))==12
    table(dest/'stud_components.csv',rows0)
    print('Stress residuals MPa',max(abs(r['residualAxial'])for r in rows0),max(abs(r['residualFlexural'])for r in rows0))
def inverse(source,dest,labels):
    law=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())['main_W3']
    E=206000.
    n=44522
    eq=[];sample=[];noise=[]
    alpha=np.deg2rad(np.arange(3)*120.)
    phi=np.deg2rad(np.arange(3600)*.1)
    w=(1.+2.*np.cos(phi[:,None]-alpha[None,:]))/3.
    assert abs(np.abs(w).sum(1).max()-5./3.)<2.e-15
    check=0.
    for tag in labels:
        vec,_=paired(source,tag)
        P,H,A,U=vec
        his=P['beam'][:,:240,:]
        c=coefficients(his,'main',None)
        v=bound(c,np.array([39]),np.array([-141.4158]),0.,law,quantization(his,'main'))
        h=1./v[1,0,0]
        assert 44524.54<h<44524.60
        target=(2.*10.**law['log10A'][0]*(1.-n/h))**(1./3.)
        assert target>law['lower_range_MPa'][0]
        sig=A['beam'][-2,:240,:]-H['beam'][0,:240,:]
        delta=coefficients(A['beam'][-1,:240,:]-A['beam'][-2,:240,:],'main',None)
        effect=np.max(abs(delta[0])+np.hypot(delta[1],delta[2]))
        ax,sn,co,_=coefficients(sig,'main',None)
        amp=np.hypot(sn,co)
        lower=ax-amp
        a0=lower[39]
        lim=1.e6*3.*(a0-target)/(5.*E)
        for deg in np.arange(0.,120.,.25):
            angles=alpha+np.deg2rad(deg)
            gauges=(ax[:,None]+sn[:,None]*np.sin(angles)+co[:,None]*np.cos(angles))/E
            mean=np.mean(gauges,axis=1)
            recover=2./3.*gauges@np.stack([np.cos(angles),np.sin(angles)],axis=1)
            value=E*(mean-np.linalg.norm(recover,axis=1))
            check=max(check,np.max(abs(value-lower)))
            if deg in (0.,15.,30.,45.,60.,75.,90.,105.):
                sample.append(dict(case=tag,phase=deg,strain1=gauges[39,0]*1.e6,strain2=gauges[39,1]*1.e6,strain3=gauges[39,2]*1.e6,estimated=value[39]))
        stats=[r for r in rows(dest/'force_components.csv')if r['section']=='40'and r['case']==tag]
        assert len(stats)==1 and abs(float(stats[0]['lower'])-a0)<1.e-9
        assert check<1.e-9
        eq.append(dict(case=tag,section=40,priorUpper=h,n=n,minimum=a0,required=target,margin=a0-target,lockMaxMPa=effect,
                       incrementBoundMicrostrain=lim,readingBoundMicrostrain=lim/2,maximumError=check))
        for de in np.arange(0.,8.001,.05):
            floor=a0-5.*E*de/3.e6
            noise.append(dict(case=tag,incrementMicrostrain=de,guaranteedMPa=floor,criticalMPa=target,exhausts=int(floor>=target)))
    table(dest/'three_gauges.csv',eq)
    table(dest/'gauge_values.csv',sample)
    table(dest/'gauge_limits.csv',noise)
    print('Section 40',eq,'MPa',check)
def main():
    source=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
    compare(source,out)
    inverse(source,out,sys.argv[3:])
if __name__=='__main__':main()
