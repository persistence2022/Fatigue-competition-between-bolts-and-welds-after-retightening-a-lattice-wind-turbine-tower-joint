from pathlib import Path
import numpy as np
import pandas as pd
import json
base=Path(__file__).resolve().parent/'kk_pair'
rows=[]
for case in ['source','kkAB','kkBA','kkRplus']:
    frames=pd.read_csv(base/(case+'_frames.csv'))
    history=pd.read_csv(base/(case+'_history.csv'))
    native=json.loads((base/(case+'_solver_check.json')).read_text('utf8'))
    if case!='source':
        increments=pd.read_csv(base/(case+'_increment_check.csv'),dtype={'attempt':str})
        accepted=increments.loc[~increments.attempt.str.contains('U',regex=False)]
        assert len(accepted)==len(frames)==native['n_converged']
        assert len(increments)-len(accepted)==native['failed_attempts']
        assert accepted.iterations.max()==native['max_iterations']
        assert np.array_equal(accepted.increment,frames.increment)
        np.testing.assert_allclose(accepted.step_time,frames.time,atol=5e-6,rtol=0)
    with np.load(base/(case+'_fields.npz')) as source:
        contact=source['contact']
    assert contact.shape[0]==len(frames)
    for index,frame in frames.iterrows():
        subset=history[(history.step==frame.step)&(abs(history.time-frame.time)<1e-7)].set_index('variable')
        assert subset.index.is_unique
        result=dict(case=case,step=frame.step,frame=int(frame.frame))
        for name,start in [('CFN',9),('CFS',6)]:
            surface=contact[index,:,start:start+3].sum(axis=0)
            recorded=subset.loc[[name+str(k) for k in (1,2,3)],'value'].to_numpy()
            error=np.linalg.norm(surface+recorded)
            scale=np.linalg.norm(recorded)
            relative=error/max(1.,scale)
            assert relative<1e-5
            result.update({name+'_error_N':error,name+'_relative':relative,name+'_norm_N':scale})
        for variable in ['ALLSE','ALLFD','ALLIE','ALLAE','ALLWK','ALLSD','ALLVD','ETOTAL','CAREA']:
            result[variable]=subset.value.get(variable,np.nan)
        rows.append(result)
    el=pd.DataFrame([row for row in rows if row['case']==case])
    assert len(el)==native['n_matched_history_points']
    for var in ['CFN','CFS']:
        np.testing.assert_allclose(el[var+'_relative'].max(),native['max_'+var+'_relative'],rtol=1e-10,atol=1e-18)
    if case!='source':
        span=el.ETOTAL.max()-el.ETOTAL.min()
        np.testing.assert_allclose(span/el.ALLSE.abs().max(),native['ETOTAL_span_over_peak_ALLSE'],rtol=1e-10,atol=1e-18)
        np.testing.assert_allclose((el.ALLAE/el.ALLSE).abs().max(),native['max_abs_ALLAE_over_ALLSE'],rtol=1e-10,atol=1e-18)
pd.DataFrame(rows).to_csv(base/'balance.csv',index=False,encoding='utf-8-sig')
print('Contact equilibrium and solver increment checks',len(rows),'saved frames')
