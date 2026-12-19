from pathlib import Path
import numpy as np
import pandas as pd
import json
base=Path(__file__).resolve().parent/'kk_pair'
rows=[]
for case in ['source','kkAB','kkBA','kkRplus']:
    frames=pd.read_csv(base/(case+'_frames.csv'))
    history=pd.read_csv(base/(case+'_history.csv'))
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
    assert len(el)==len(frames)
pd.DataFrame(rows).to_csv(base/'balance.csv',index=False,encoding='utf-8-sig')
print('Contact equilibrium from paired fields',len(rows),'saved frames')
