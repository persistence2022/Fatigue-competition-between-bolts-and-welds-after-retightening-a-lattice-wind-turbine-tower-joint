from pathlib import Path
import numpy as np,pandas as pd,gzip,sys,json
o=Path(__file__).resolve().parent;p=o/'kk_pair';s=p/'sn';new=o.parent/'competition/data'
py=s/'archive/scalar_archive.py'
sys.path.insert(0,str(py.parent));from scalar_archive import damage
curves=json.loads((s/'curves.json').read_text('utf8'));W=pd.read_csv(s/'weld_stations.csv').set_index(['hotspot','station'])
B=pd.read_csv(p/'kkAB_beam_keys.csv');sb=B.set_index(['bolt_id','instance','element','integration_point']);out=[]
pick=[]
for ch in pd.read_csv(s/'channel_summary.csv').channel:
    keys=[tuple(json.loads(v)) for v in gzip.open(new/(ch+'.keys.gz'),'rt',encoding='utf8')]
    sem=np.fromfile(new/(ch+'.bin'),dtype='<f8').reshape(7,-1)[2];D=np.fromfile(s/(ch+'_damage_f64.bin'),dtype='<f8').reshape(5,-1)
    choose=[0,int(np.argmax(sem)),*np.argmax(D,axis=1).tolist()]
    if ch.startswith('main'):choose.extend([3*1440,3*1440+np.argmax(sem[3*1440:4*1440])])
    for index in sorted(set(choose)):pick.append((ch,index,keys[index],sem[index],D[:,index]))
keys=sorted(set(r[2]for r in pick),key=str)
w=np.load(s/'old_witness_traces.npz');refkeys=[tuple(json.loads(k))for k in w['material_key']];assert keys==refkeys
X=np.load(p/'kkAB_fields.npz');Y=np.load(p/'kkRplus_fields.npz')
wlookup={tuple(row):j for j,row in enumerate(W.index.to_list())}
blookup={tuple(row):j for j,row in enumerate(sb.index.to_list())}
for ch,index,k,old,values in pick:
    if len(k)==5:
        rad=21.653 if k[0].startswith('main')else 12.095;theta=k[-1]*np.pi/180
        conv=lambda a:a[:,0]/(np.pi*rad**2)+(a[:,3]*np.sin(theta)-a[:,4]*np.cos(theta))/(np.pi*rad**3/4)
        H=conv(X['beam'][:,blookup[k[:-1]]]);R=conv(Y['beam'][:,blookup[k[:-1]]])
        c=curves[ch];th=25.
    else:
        theta=k[-1]*np.pi/180;conv=lambda a:a[:,0]*np.cos(theta)**2+a[:,1]*np.sin(theta)**2+2*a[:,2]*np.cos(theta)*np.sin(theta)
        H=conv(X['weld'][:,wlookup[k[:-1]]]);R=conv(Y['weld'][:,wlookup[k[:-1]]]);c=curves['weld'];th=W.loc[k[:-1],'thickness_mm']
    traces=[w['stress_MPa'][:,keys.index(k)],H[15:24],R[4:13],np.r_[H[15],R[:5]],np.r_[H[15],R[:13]],H[15:32]]
    for phase,signal,expected in zip(['old','H','R','OP','JOIN','H_TWO'],traces,[old,*values]):
        calc=damage(signal,c,th);ae=abs(calc-expected);rel=ae/expected if expected else (0. if calc==0. else np.inf)
        out.append(dict(channel=ch,row=index,key=json.dumps(k),phase=phase,reference=expected,independent=calc,abs_error=ae,relative=rel))
t=pd.DataFrame(out);t.to_csv(s/'scalar_witness_check.csv',index=False,encoding='utf-8-sig',float_format='%.17g')
print(t.groupby('phase')[['relative','abs_error']].max().to_string())
assert np.all((t.relative<=1e-8)|(t.abs_error<=1e-25))
