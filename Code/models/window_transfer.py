from pathlib import Path
import sys,math,json
import numpy as np
from transition import charges
from paths import firstrecord
from response import rows
from recover import table,stress

def fibre(v):
    return stress(v[:,None,:],'main',np.array([-141.4157]))[:,0,0]

def charge(y,fatigue):
    return math.fsum(r['damage'] for r in charges(y,fatigue))

def windows(inp,directory,out):
    out.mkdir(parents=True,exist_ok=True)
    samples=rows(directory/'window_samples.csv')
    vertices=rows(directory/'vertices.csv')
    codes=['D'+str(k+1) for k in range(7)]
    fatigue=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())['main_W3']
    prior=fibre(np.load(inp/'histories/W225.npz')['beam'][:,39])
    rate=charge(prior,fatigue)
    assert abs(1/rate-44524.5543)<.001
    fixed=39
    load={};data={};index={};label={};trace=[];part=[];summary=[];models=[];comparisons={}
    for code in codes:
        v=[r for r in vertices if r['case']==code]
        label[code]=v[0]['dlc']
        original=[r for r in samples if r['dlc']==label[code]]
        assert len(v)==17 and len(original)==81
        index[code]=np.array([int(x['use17'])==1 for x in original])
        load[code]=np.array([[float(x['q']),float(x['Mz_kNm'])/1.e3] for x in original])
        assert np.array_equal(load[code][index[code]],np.array([[float(x['q']),float(x['Mz_kNm'])/1.e3] for x in v]))
        for arm in ('H','R'):
            y=firstrecord(inp,code+arm)
            locked=y['starts']['locked']
            q=y['beam'][:,fixed]
            prefix=q[:locked+1]
            inc=q[y['vertex']]-q[locked]
            data[code,arm]=(prefix,inc,q)
    for code in codes:
        other=[k for k in codes if k!=code]
        train=np.vstack([load[k][index[k]] for k in other])
        assert len(train)==102 and code not in other
        for arm in ('H','R'):
            prefix,inc,allsteps=data[code,arm]
            truth=fibre(inc)
            offset=fibre(prefix)
            raw=charge(fibre(allsteps),fatigue)/rate
            byknot=charge(np.r_[offset,offset[-1]+truth],fatigue)/rate
            record=dict(case=code,dlc=label[code],arm=arm)
            comparisons[code,arm]={'finiteElement':raw,'vertex':byknot}
            for k,name in [(1,'bending'),(2,'synchronous')]:
                train_inc=np.vstack([data[j,arm][1] for j in other])
                a=train[:,:k]
                coef,_,rank,_=np.linalg.lstsq(a,train_inc,rcond=None)
                assert rank==k
                v=fibre(coef)
                assert np.allclose(np.linalg.solve(a.T@a,a.T@fibre(train_inc)),v,atol=1.e-10,rtol=1.e-10)
                for z in range(k):
                    models.append(dict(**record,model=name,load=('q','Mz_MNm')[z],force=coef[z,0],moment1=coef[z,1],moment2=coef[z,2],slope=v[z]))
                estimate=load[code][:,:k]@v
                knot=estimate[index[code]]
                diff=knot-truth
                r17=charge(np.r_[offset,offset[-1]+knot],fatigue)/rate
                r81=charge(np.r_[offset,offset[-1]+estimate],fatigue)/rate
                comparisons[code,arm][name+'17']=r17
                comparisons[code,arm][name+'81']=r81
                detail=dict(**record,model=name)
                summary.append(dict(**detail,usedRecords=len(other),testKnots=len(diff),biasMPa=diff.mean(),rmsMPa=np.sqrt((diff*diff).mean()),maxMPa=abs(diff).max(),trueRange=np.ptp(truth),fit17Range=np.ptp(knot),fit81Range=np.ptp(estimate),deltaRange=np.ptp(knot)-np.ptp(truth),samplingRange=np.ptp(estimate)-np.ptp(knot),feCost=raw,vertexCost=byknot,fit17Cost=r17,fit81Cost=r81,samplingCost=r81-r17))
                j=0
                for i,u in enumerate(estimate):
                    active=index[code][i]
                    trace.append(dict(**detail,idx=i+1,knot=int(active),q=load[code][i,0],Mz_MNm=load[code][i,1],estimatedMPa=u,referenceMPa=truth[j] if active else None))
                    j+=int(active)
                assert j==len(truth)
    for code in codes:
        q={k:comparisons[code,'R'][k]-comparisons[code,'H'][k] for k in comparisons[code,'H']}
        part.append(dict(case=code,dlc=label[code],**q))
    table(out/'fibre_coefficients.csv',models)
    table(out/'fibre_test.csv',summary)
    table(out/'fibre_series.csv',trace)
    table(out/'fibre_comparison.csv',part)
    assert len(summary)==28 and len(trace)==2268
    print('Seven load classes',len(summary),flush=True)
if __name__=='__main__':windows(*[Path(x) for x in sys.argv[1:4]])
