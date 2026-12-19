from pathlib import Path
import json
import numpy as np
import pandas as pd
folder=Path(__file__).resolve().parent
field=np.load(folder/'pressure_inputs.npz')
return_shear=np.load(folder/'return_shear.npz')['field']
knots=field['Henvq']
checks=field['Hcheckq']
cycles=[(0.,5.), (5.,-5.), (-5.,checks[-1])]
legs=[]
for index,(start,end) in enumerate(cycles):
    points=np.unique(np.r_[start,end,knots[(knots>min(start,end))&(knots<max(start,end))],checks if index==2 else []])
    legs.append(points if end>start else points[::-1])
queries=np.unique(np.concatenate(legs))
def pressures(q,p):
    return np.column_stack([np.interp(queries,q,col) for col in p.T])
envelope=pressures(knots,field['HenvP'])
measured=pressures(np.r_[-5.,checks],np.vstack((field['HenvP'][0],field['HcheckP'])))
area=pd.read_csv(folder/'patch_geometry.csv').tributary_area_mm2.to_numpy()
gain=(field['Hshear5']-field['Hshear-5'])/10.
direction=gain/np.maximum(1e-14,np.linalg.norm(gain,axis=1))[:,None]
ref=pd.read_csv(folder/'shear_return_check.csv')
errors=[]
for name,rows in ref.groupby('method'):
    vec=name.startswith('vector')
    v=field['Hshear0'].copy() if vec else np.sum(direction*field['Hshear0'],axis=1)
    rate=gain if vec else np.linalg.norm(gain,axis=1)
    for leg,nodes in enumerate(legs):
        for last,q in zip(nodes,nodes[1:]):
            v += (q-last)*rate
            lookup=measured if leg==2 and name.endswith('observed_pressure') else envelope
            cap=.3*lookup[np.searchsorted(queries,q)]
            if vec:
                norm=np.linalg.norm(v,axis=1)
                hit=norm>cap
                v[hit]=v[hit]/norm[hit,None]*cap[hit,None]
            elif name!='secant':
                v=np.sign(v)*np.minimum(np.abs(v),cap)
            if leg==2 and q in checks:
                obs=return_shear[list(checks).index(q)]
                true=np.einsum('ij,ij->i',direction,obs)
                est=np.einsum('ij,ij->i',direction,v) if vec else v
                score=np.sqrt(np.average((est-true)**2,weights=area))
                table=rows.loc[np.isclose(rows.q,q,rtol=0,atol=1e-13),'projected_field_rms_error_MPa']
                assert len(table)==1
                errors.append(abs(score-table.iloc[0]))
assert len(errors)==55 and max(errors)<5e-12
receipt=dict(methods=5,frames=11,rows_compared=len(errors),material_surface_nodes=len(area),max_absolute_difference_MPa=max(errors),tolerance_MPa=5e-12,
    means_MPa={name:float(g.projected_field_rms_error_MPa.mean()) for name,g in ref.groupby('method')})
(folder/'return_verify.json').write_text(json.dumps(receipt,indent=2),encoding='utf8')
print(json.dumps(receipt))
