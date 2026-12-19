from pathlib import Path
import math,sys,json
import numpy as np
from probe_fields import paired,table,rows
from range_enclosure import increment
from peak_test import ledgers,low_delta
def criterion(source,bounds,folder,*tags):
    law=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())['main_W3']
    area=math.pi*21.653**2
    Z=area*21.653/4.
    mapping=rows(folder/'peak_groups.csv')
    axes=[];out=[];force=[];margin=[];curve=[]
    for history in ('full','closed'):
        data=rows(bounds/(history+'_populations.csv'))
        def prior(section,mode,way):
            return float(next(r[way]for r in data if r['key']=='prior' and r['group']==section and r['mode']==('fixed'if section in ['normal','sector'] else mode)))
        for tag in tags:
            H,R=ledgers(source,tag)
            y=R['beam'];m=R['starts']['locked']-1
            assert np.array_equal(y[0],H['beam'][0])
            move=y[m,:240]-y[0,:240]
            axial=move[:,0]/area
            bending=np.hypot(move[:,1],move[:,2])/Z
            ids=slice(30,40)
            value=(axial-bending)[ids].min()-1.e-8
            high=(axial+bending)[ids].max()+1.e-8
            cost=.5*float(increment(value,law))*(1-1.e-12)
            assert value>law['lower_range_MPa'][0]
            assert abs(value-low_delta(move[None,ids]))<2.e-8
            if history=='full' and not tag.startswith('D'):
                for j in (3,4,5,19,20,21):
                    for k in range((j-1)*10,j*10):
                        axes.append(dict(case=tag,bolt=j,section=k+1,forceN=move[k,0],M1_Nmm=move[k,1],M2_Nmm=move[k,2],axial= axial[k],bend=bending[k],
                                         lower=axial[k]-bending[k],upper=axial[k]+bending[k]))
                for x0 in np.linspace(0.,.00018,181):
                    x=float(1.e6*x0)
                    t0=law['lower_range_MPa'][0]
                    if x0>0. and 2*x0<increment(t0,law):continue
                    z=float((2.*x0*10.**law['log10A'][0])**(1./3.))
                    curve.append(dict(case=tag,ppm=x,neededMPa=z,forceKN=(z+bending[ids].max())*area/1000.))
            for mode in ('fixed','quantized'):
                q0=prior('04',mode,'low');q=prior('04',mode,'high')
                kind='open'if history=='full' else 'cyclic'
                ref=dict(case=tag,mode=mode,prior=kind)
                highR=q*(1-cost)+1.e-8
                t=math.ceil(highR)
                for n in range(t-3,math.ceil(q)):
                    delta=(2.*(1.-n/q)*10.**law['log10A'][0])**(1./3.)
                    assert delta>law['lower_range_MPa'][0]
                    margin.append(dict(**ref,n=n,loReserve=1.-n/q0,hiReserve=1.-n/q,criticalMPa=delta,marginMPa=value-delta,
                                       surplusN=np.min(move[ids,0]-(bending[ids]+delta)*area),marginRatio=1.-delta/value))
                damage={(x['arm'],x['group']):float(x['maxCost'])for x in mapping if x['case']==tag and x['mode']==mode}
                for view in ('normal','sector'):
                    lo={}
                    for arm in ('H','R'):
                        items=[prior(g,mode,'low')*(1.-damage[arm,g])-1.e-8 for g in ('04','other','side',view)]
                        assert min(items[1:])>q and all(z>0. for z in items)
                        lo[arm]=min(items)
                    assert lo['R']<=highR
                    out.append(dict(**ref,view=view,priorLo=q0,priorHi=q,stressMin=value,stressMax=high,costMin=cost,costMax=damage['R','04'],heldMax=damage['H','04'],
                                    loH=lo['H'],hiH=q,loR=lo['R'],hiR=highR,lastRMin=math.ceil(lo['R'])-1,lastRMax=t-1,lastHMin=math.ceil(lo['H'])-1,lastHMax=math.ceil(q)-1,
                                    firstFailR=t,lastPassH=math.ceil(lo['H'])-1,lossLo=lo['H']-highR,lossHi=q-lo['R']))
            print(kind,tag,value,1.e6*cost,t,math.ceil(lo['H'])-1,flush=True)
    for k,t in [('force_components',axes),('reserve_thresholds',margin),('reserve_inversion',curve),('registration_independent',out)]:
        table(folder/(k+'.csv'),t)
if __name__=='__main__':criterion(*[Path(p) for p in sys.argv[1:4]],*sys.argv[4:])
