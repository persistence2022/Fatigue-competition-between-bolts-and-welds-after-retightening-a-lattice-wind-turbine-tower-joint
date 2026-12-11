from pathlib import Path
import json
import hashlib
import platform
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
WORK=HERE.parent
DATA=WORK/'competition/data'
OUT=WORK/'results'
CHECK=WORK/'loading/crosscheck'
def get(path):return pd.read_csv(path,float_precision='round_trip')
def read_binary(name):
    return np.fromfile(DATA/(name+'.bin'),dtype='<f8').reshape(7,-1)
def relative(a,b):
    a=np.asarray(a);b=np.asarray(b);return float(np.nanmax(abs(a-b)/np.maximum(1,abs(b))))
def models(bolt):return read_binary('main_'+bolt).reshape(7,24,10,144)
def main():
    d=get(OUT/'decision.csv');assert len(d)==20224
    labels=['U','W45','W225','L0','L1','H0','H1']
    direct=np.empty(len(d));first,dest=np.empty(len(d),int),np.empty(len(d),int)
    mm={b:models(b) for b in d.bolt.unique()}
    for (a,b,t,w,v,n),grp in d.groupby(['old','future','bolt','weld','view','n'],sort=False):
        i,j=labels.index(a),labels.index(b);M=mm[t];p=M[i];f=M[j]


        section=f.max(axis=2)
        full=np.min(np.divide(1-n*p.max(axis=2),section,out=np.full_like(section,np.inf),where=section>0),axis=1)
        aligned=np.min(np.divide(1-n*p,f,out=np.full_like(f,np.inf),where=f>0),axis=(1,2))
        fresh=1/f.max()
        target=np.where(grp.idUp.to_numpy()>0,grp.idUp.to_numpy()-1,np.argmin(aligned))
        o=np.minimum(grp.side,grp.toe).to_numpy()
        for loc,ix in enumerate(grp.index):
            direct[ix]=np.min(full[np.arange(24)!=target[loc]])/o[loc]
        limits=np.column_stack([np.full(len(grp),aligned.min()),grp.side,grp.toe])
        caps=limits.copy();caps[:,0]=fresh
        first[grp.index]=((abs(limits-limits.min(axis=1,keepdims=True))<=1e-9*limits.min(axis=1,keepdims=True))*[1,2,4]).sum(axis=1)
        dest[grp.index]=((abs(caps-caps.min(axis=1,keepdims=True))<=1e-9*caps.min(axis=1,keepdims=True))*[1,2,4]).sum(axis=1)
    ratio_error=relative(d.ratioOther,direct)
    assert ratio_error<1e-12 and np.array_equal(first,d.firstMask) and np.array_equal(dest,d.capGroupMask)
    assert np.allclose(np.minimum(d.ratioOther,1),d.cappedRatioOther,rtol=1e-12,atol=0)
    assert ((d.ratioOther>=1)==(d.cappedRatioOther>=1)).all()
    grid=d[d.kind=='grid'].copy()
    grid['sufficient']=grid.ratioOther>=1
    grid['equal']=np.isclose(grid.onlyTarget,grid.allKnown,rtol=1e-9,atol=1e-12)
    grid['gain']=grid.allKnown>1.1+1e-12
    summary=grid.groupby(['old','future','radius']).agg(configurations=('n','count'),sufficient=('sufficient','sum'),equal=('equal','sum'),
                            uncapped_min=('ratioOther','min'),uncapped_median=('ratioOther','median'),uncapped_max=('ratioOther','max'),
                            certified_with_restricted_angles=('gain','sum')).reset_index()
    assert (grid.loc[grid.sufficient,'equal']).all()
    summary.to_csv(HERE/'fixed_target_competition.csv',index=False)
    budgets=[]
    for col,idcol in [('lower','id'),('coupled',None),('peakFloor','peakId'),('forceFloor','forceId')]:
        for scope,subset in [('all_available',grid),('three_spatial_fields',grid[grid.forceFloor.notna()])]:
            for rad,block in subset.groupby('radius'):
                usable=block[block[col].notna()]
                budgets.append({'scope':scope,'angular_halfwidth':rad,'policy':col,'eligible':len(usable),
                                'registration':'common' if col=='coupled' else 'independent','action_budget':1,
                                'strict_ten_percent':int((usable[col]>1.1+1e-12).sum())})
    pd.DataFrame(budgets).to_csv(HERE/'single_action_comparison.csv',index=False)
    def check_record(filename, independent, keys, cols):
        aa=get(OUT/filename); bb=get(CHECK/independent)
        both=aa.merge(bb,on=keys,validate='1:1',suffixes=('','_alt'))
        assert len(both)==len(aa)==len(bb)
        delta={key:relative(both[key],both[key+'_alt']) for key in cols}
        assert max(delta.values())<1e-9,(filename, delta)
        return {'rows':len(aa),'relative_scaled_error':delta}
    ages=check_record('phase_onset.csv','age_direct.csv',['weld','tau','shift'],['onset','blocks','cap'])
    windows=check_record('robust_onset.csv','robust_direct.csv',['weld','tau','radius'],['possible','guaranteed','windowBlocks'])
    sensors=check_record('sensor_budget.csv','sensor_direct.csv',['old','future','x','radius','centre'],['target','none','targetOnly','bestOne','allKnown','minSensors'])
    new_sensor=get(OUT/'sensor_budget.csv')
    seven=new_sensor[new_sensor.minSensors==7]
    threshold=get(OUT/'robust_onset.csv').query('weld=="IIW_sector" and tau==1.1 and radius==180').iloc[0]
    info=get(OUT/'information.csv')
    assert np.array_equal(np.minimum(info.ratioOther,1),info.cappedRatioOther)
    stats={'decision_rows':len(d),'grid_rows':len(grid),'independent_raw_ratio_all_rows_max_relative_error':ratio_error,
           'grid_ratio_above_one':int((grid.ratioOther>1).sum()),
           'ratio_max':float(grid.ratioOther.max()),'ratio_min':float(grid.ratioOther.min()),'ratio_median':float(grid.ratioOther.median()),
           'sufficient_all_grid':int(grid.sufficient.sum()),'equal_all_grid':int(grid.equal.sum()),
           'equal_without_sufficiency':int((grid.equal&~grid.sufficient).sum()),'sufficient_and_informative_gain':int((grid.gain&grid.sufficient).sum()),
           'tied_first_masks':int((~grid.firstMask.isin([1,2,4])).sum()),'tied_cleared_masks':int((~grid.capGroupMask.isin([1,2,4])).sum()),
           'history_peak_units':{'critical_exposure':threshold.guaranteed,'equivalent_remaining_old_blocks':threshold.windowBlocks},
           'age_check':ages,'window_check':windows,'measurement_check':sensors,'seven_bolt_reports':len(seven),
           'minimum_force_rule_coverage':int(grid.forceFloor.notna().sum()),'numpy':np.__version__,'python':platform.python_version()}
    (HERE/'configuration_checks.json').write_text(json.dumps(stats,indent=2,ensure_ascii=False),encoding='utf8');print(json.dumps(stats,ensure_ascii=False))
if __name__=='__main__':main()
