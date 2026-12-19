from pathlib import Path
import pandas as pd
import numpy as np
p=Path(__file__).resolve().parent
x=np.load(p/'pressure_inputs.npz')
g=pd.read_csv(p/'patch_geometry.csv');b=pd.read_csv(p/'bolt_inputs.csv').set_index('bolt_id')
a=g.tributary_area_mm2.to_numpy()
q=x['Henvq'];P=x['HenvP'];j=np.where(q==0)[0][0]
d=(x['Hshear5']-x['Hshear-5'])/10
slope=np.linalg.norm(d,axis=1)
t0=np.sum(x['Hshear0']*d,axis=1)/np.maximum(1e-14,slope)
sel=(g.nearest_main=='main_04').to_numpy()
extra=(b.loc['main_04','U_axial_N']-b.loc['main_04','H_axial_N'])/(P[j,sel]@a[sel])*P[j]

mask=sel & (P.min(axis=0)>.05)
assert mask.any()
i=np.argmax(np.where(mask,slope,-1))
pr=P[:,i]
t=float(np.clip(t0[i],-.3*pr[j],.3*pr[j]))
E=206000.
L=100.
truth=[]
for arm in ['H','Rplus']:
    for order in [1,-1]:
        uu=0.; sig=0.; path=[]
        for k,qq in enumerate([0.,5*order,-5*order,0.,0.,3.,-3.,0.]):
            cap=.3*(np.interp(qq,q,pr)+(extra[i] if arm=='Rplus' and k>=4 else 0.))
            pos=(t+slope[i]*qq)*L/E
            sig=np.clip(sig+(pos-uu)*E/L,-cap,cap);uu=pos
            path.append((pos,cap,sig,qq,k))
        case='%s_%s'%(arm,('AB' if order==1 else 'BA'))

        truth.append((case,path))
lines=['*Heading','Scalar slider verification via four independent T3D2 bars','*Node']
for n in range(4): lines.extend(['%d, 0., %d., 0.'%(2*n+1,n),'%d, 100., %d., 0.'%(2*n+2,n)])
lines+=['*Element,type=T3D2,elset=BAR']+['%d,%d,%d'%(n+1,2*n+1,2*n+2)for n in range(4)]
lines+=['*Nset,nset=ALL,generate','1,8,1','*Solid Section,elset=BAR,material=STEEL','1.,','*Material,name=STEEL','*Elastic','206000.,0.3','*Plastic','0.000001,0.,0.000001','200.,0.,200.','*Initial Conditions,type=TEMPERATURE','ALL,%.14g'%(.3*pr[j]),'*Boundary']
for n in range(4):lines+=['%d,1,3'%(2*n+1),'%d,2,3'%(2*n+2)]
rows=[]
for k in range(8):
    lines+=['*Step,name=S%d,nlgeom=NO,inc=200'%k,'*Static','0.25,1.,1e-8,0.25','*Boundary']
    for n,(case,path) in enumerate(truth):
        pos,cap,sig,qq,_=path[k]
        lines+=['%d,1,1,%.15g'%(2*n+2,pos)]
        rows.append(dict(case=case,element=n+1,step='S%d'%k,node=int(g.node.iloc[i]),probe_q=qq,U_mm=pos,cap_MPa=cap,reference_MPa=sig))
    lines+=['*Temperature']
    for n,(case,path) in enumerate(truth):
        cap=path[k][1]
        lines+=['%d,%.15g'%(m,cap)for m in [2*n+1,2*n+2]]
    lines+=['*Output,field,frequency=1','*Element Output,elset=BAR','S,PEEQ','*Node Output','RF,U','*End Step']
(p/'slider4.inp').write_text('\n'.join(lines)+'\n',encoding='ascii')
pd.DataFrame(rows).to_csv(p/'benchmark_reference.csv',index=False)
print('node',g.node.iloc[i],'rows',len(rows),'yielded',sum(abs(a['reference_MPa'])==a['cap_MPa'] for a in rows))
