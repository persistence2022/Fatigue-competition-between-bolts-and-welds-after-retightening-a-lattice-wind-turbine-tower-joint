from pathlib import Path
import json,sys,math
import numpy as np
from response import rows
from paths import firstrecord
from recover import table
from whole_records import amplitude
from window_transfer import fibre,charge
from transition import charges
from fractions import Fraction

def direct(inp,archive,out,sets=('D1c','D1','D1d')):
    out.mkdir(exist_ok=True,parents=True)
    raw=rows(archive/'vertices.csv')
    plans={l:[v for v in raw if v['case']==l] for l in sets}
    long=sets[-1]
    where=[p['time_s'] for p in plans[long]]
    assert len(where)==len(set(where)) and np.all(np.diff(np.array(where,float))>0)
    thick=np.load(inp/'histories/W225.npz')['DNV_thickness']
    curve=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())['main_W3']
    rate=charge(fibre(np.load(inp/'histories/W225.npz')['beam'][:,39]),curve)
    def value(signal):
        parts=charges(signal,curve)
        return sum((Fraction(r['damage'])for r in parts),Fraction())/Fraction(rate)
    groups={'04':slice(30,40),'other':np.r_[0:30,40:240],'side':slice(240,960),'normal':slice(960,None),'sector':slice(960,None)}
    metrics=[];ledgers=[];checks=[];signals=[];per_arm={}
    for arm in ('H','R'):
        reference=firstrecord(inp,long+arm)
        ref=reference['vertex']
        anchor=reference['starts']['locked']
        original=np.concatenate([reference['beam'],reference['DNV']],axis=1)
        truth=fibre(reference['beam'][:,39])
        truthAll=value(truth)
        truthNodes=value(np.r_[truth[:anchor+1],truth[ref]])
        fits={}
        if (out/'fibre_series.csv').is_file():
            for model in ['bending','synchronous']:
                ext=[w for w in rows(out/'fibre_series.csv')if w['case']=='D1' and w['model']==model and w['arm']==arm]
                assert len(ext)==81 and len(ref)==81
                fit=np.array([float(x['estimatedMPa'])for x in ext])
                fits[model]=fit
                residual=fit-(truth[ref]-truth[anchor])
                predicted=value(np.r_[truth[:anchor+1],truth[anchor]+fit])
                for region,mask in [('all',np.ones(len(fit),bool)),('omitted',np.array([int(w['knot'])==0 for w in ext]))]:
                    diff=residual[mask]
                    checks.append(dict(arm=arm,model=model,region=region,n=len(diff),biasMPa=diff.mean(),rmsMPa=np.mean(diff**2)**.5,maxMPa=abs(diff).max(),modelCost=float(predicted),nodeCost=float(truthNodes),difference=float(predicted-truthNodes)))
        for tag in sets:
            idx=np.array([where.index(x['time_s'])for x in plans[tag]])
            assert np.all(np.diff(idx)>0) and idx[0]==0 and idx[-1]==len(where)-1
            for j,row in zip(idx,plans[tag]):
                assert all(row[q]==plans[long][j][q] for q in ('My_kNm','Mz_kNm','q','record'))
            record=firstrecord(inp,tag+arm)
            assert record['starts']['locked']==anchor
            nodes=record['vertex']
            sig=fibre(record['beam'][:,39])
            assert np.array_equal(sig[:anchor+1],truth[:anchor+1])
            diff=np.concatenate([record['beam'],record['DNV']],axis=1)[nodes]-original[ref[idx]]
            points=sig[nodes]-truth[ref[idx]]
            assert len(points)==len(idx)
            for group,sec in groups.items():
                shift=amplitude(diff[:,sec],group,thick)
                time,s=np.unravel_index(shift.argmax(),shift.shape)
                metrics.append(dict(case=tag,arm=arm,knots=len(nodes),group=group,maxDiffMPa=shift[time,s],maxTime_s=where[idx[time]],maxSection=int(np.arange(diff.shape[1])[sec][s])+1,rmsOfMaxMPa=np.sqrt((shift.max(axis=1)**2).mean())))
            for j,i,short,high in zip(idx,nodes,sig[nodes],truth[ref[idx]]):
                row=dict(case=tag,arm=arm,knots=len(nodes),sample=j+1,time_s=where[j],computedMPa=short-sig[anchor],denseMPa=high-truth[anchor],shiftMPa=short-high)
                for k,y in fits.items():row[k+'MPa']=y[j]
                signals.append(row)
            complete=value(sig)
            limited=value(np.r_[sig[:anchor+1],sig[nodes]])
            cut=value(np.r_[truth[:anchor+1],truth[ref[idx]]])
            parts=[complete-limited,limited-cut,cut-truthNodes,truthNodes-truthAll]
            assert sum(parts)==complete-truthAll
            if tag==long:
                assert complete==truthAll and limited==cut==truthNodes and max(abs(points))==0.
            per_arm[tag,arm]=[complete,truthAll,*parts,complete-truthAll]
    names=['computed','dense','coarseSteps','commonNodes','sampling','denseSteps','difference']
    for tag in sets:
        for what in ('H','R','RminusH'):
            costs=per_arm[tag,what] if what!='RminusH' else [v-u for v,u in zip(per_arm[tag,'R'],per_arm[tag,'H'])]
            assert sum(costs[2:-1])==costs[-1]==costs[0]-costs[1]
            ledgers.append(dict(case=tag,knots=len(plans[tag]),arm=what,**dict(zip(names,map(float,costs)))))
    table(out/'density_components.csv',ledgers)
    table(out/'density_stresses.csv',signals)
    table(out/'density_directions.csv',metrics)
    if checks:table(out/'density_models.csv',checks)
    print('Density',len(metrics),len(ledgers),len(signals),len(checks),flush=True)
if __name__=='__main__':
    direct(*[Path(t)for t in sys.argv[1:4]])
