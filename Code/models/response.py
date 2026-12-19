from pathlib import Path
import numpy as np,csv,gzip,re
def basis(txt,rows):
 xyz=np.array([[float(v)for v in s.split(',')[1:4]]for s in re.findall(r'(?m)^\*Node\n([^\n]+)',txt[txt.index('*Assembly'):])[:5]])
 assert xyz.shape==(5,3)
 A=np.zeros((3,6))
 for t in re.finditer(r'\*Nset, nset=_T-(\S+), internal\n(.*?)\*Transform, nset=_T-\1\n([^\n]+)',txt,re.DOTALL):
  keys=re.findall(r'_PickedSet\d+',t.group(2))
  assert len(keys)==2
  reg=re.search(r'\*Nset, nset='+keys[0]+r', internal\n\s*(\d+),',txt)
  position=xyz[int(reg.group(1))-1]
  ax=np.array([float(v) for v in t.group(3).split(',')])
  x=ax[:3]/np.linalg.norm(ax[:3]);z=np.cross(x,ax[3:]);z/=np.linalg.norm(z)
  M=np.vstack((x,np.cross(z,x),z));assert np.max(abs(M@M.T-np.eye(3)))<1.e-12
  sub=[a for a in rows if a['region'] in keys];assert len(sub)==6
  V=np.zeros((3,6))
  for r in sub:V[:,int(r['dof'])-1]=[float(r[k])for k in ('permanent','per_q','per_torsion_kNm')]
  A[:,:3]+=V[:,:3]@M
  A[:,3:]+=V[:,3:]@M+np.cross(position,V[:,:3]@M)
 return A

from recover import table
import json,os,sys
def rows(f):
 with f.open(encoding='utf-8-sig',newline='')as stream:return list(csv.DictReader(stream))
def index(base):
 k=base/'intervention/kk_pair'
 raw=rows(k/'kkAB_beam_keys.csv')
 l={(v['instance'],int(v['element'])):i for i,v in enumerate(raw)}
 ix=[l['LS2-1',j+1]for j in range(240)]+[l['LS1-1',j+1]for j in range(720)]
 ww={(v['hotspot'],int(v['station'])):i for i,v in enumerate(rows(k/'kkAB_weld_keys.csv'))}
 wkeys=[json.loads(r)[:2]for r in gzip.open(base/'competition/data/weld_DNV_normal.keys.gz','rt',encoding='utf8')]
 iw=[ww[tuple(key)]for key in wkeys]
 assert sorted(ix)==list(range(960)) and sorted(iw)==list(range(1396))
 return ix,iw,wkeys
def convert(base,directory,out,job):
 k=base/'intervention/kk_pair'
 for tag in ['beam','weld']:assert rows(k/('kkAB_'+tag+'_keys.csv'))==rows(directory/(job+'_'+tag+'_keys.csv'))
 ix,iw,_=index(base)
 y=np.load(directory/(job+'_fields.npz'));frames=rows(directory/(job+'_frames.csv'))
 rf=np.load(directory/(job+'_reactions.npy'))
 assert len(rf)==len(frames)==len(y['beam'])==len(y['weld'])
 v=rows(directory/(job+'_history.csv'));series={};labs=sorted(set(d['variable'] for d in v))
 for q in v:
  lab=(q['step'],q['variable'])
  series.setdefault(lab,[]).append((float(q['time']),float(q['value'])))
 data=[]
 for i,f in enumerate(frames):
  yrow={}
  for lab in labs:
   points=series[f['step'],lab]
   t=float(f['time']);k0=min(points,key=lambda a:abs(a[0]-t))
   assert abs(k0[0]-t)<1e-5,(job,lab,t,k0)
   yrow[lab]=k0[1]
  data.append(yrow)
 assert all(y0['ALLIE']>0 for y0 in data)
 payload=dict(beam=y['beam'][:,ix,:][:,:,[0,3,4]],DNV=y['weld'][:,iw],reaction=rf,step=np.array([q['step']for q in frames]),increment=np.array([int(q['increment'])for q in frames]),time=np.array([float(q['time'])for q in frames]),variables=np.array(labs),history=np.array([[s[k]for k in labs]for s in data]))
 if y['contact'].shape[1]:
  assert np.array_equal(y['node_ids'],np.array([int(q['node'])for q in rows(base/'intervention/patch_geometry.csv')]))
  payload.update(patch=y['contact'][:,:,:3])
 for a in payload.values():
  if a.dtype.kind=='f':assert np.isfinite(a).all()
 out.mkdir(exist_ok=True,parents=True)
 np.savez_compressed(out/(job+'.npz'),**payload)
 print('record',job,len(frames),flush=True)
def applied(arr,tag,vertices):
 if tag.startswith(('coupledD2','slipD2')):tag=tag[tag.index('D2'):]
 prior=np.zeros(2)
 path={'ML001_P05':[5.,0.],'ML002_M05':[-5.,0.],'ML003_P05':[5.,0.],'HIST_01':[.5,0],'HIST_02':[-.5,0],'HIST_03':[0,0],'ADJUST':[0,0],'LOCK':[0,0],'TEST1_04':[.25,0],'TEST1_05':[-.25,0],'TEST1_06':[0,0]}
 for r in vertices:
  if r['case']==tag[:-1]:path['PATH_%02d'%int(r['vertex'])]=[float(r['q']),float(r['Mz_kNm'])]
 if tag[:-1]=='D2p':
  cycle=[r for r in vertices if r['case']=='D2']
  assert len(cycle)==17
  for k,r in enumerate(cycle*3):
   path['PATH_%02d'%(k+1)]=[float(r['q']),float(r['Mz_kNm'])]
 loads=[]
 for st,t in zip(arr['step'],arr['time']):
  post=np.array(path[st]);loads.append((1-t)*prior+t*post)
  if abs(t-1)<1.e-10:prior=post
 return np.array(loads)
def balance(base,models,vertices,out,jobs):
 parent=gzip.decompress((base/'intervention/kk_pair/parent225.inp.gz').read_bytes()).decode('ascii').replace('\r','')
 conventional=basis(parent,rows(models/'influence.csv'))
 recovered=basis(parent,rows(models/'recovered_influence.csv')) if 'basisH'in jobs or 'basisR'in jobs else None
 cases=rows(vertices)
 full=[];summary=[]
 for j in jobs:
  mat=recovered if j in ('basisH','basisR')else conventional
  y=np.load(base/('response/'+j+'.npz'))
  loads=applied(y,j,cases)
  scale=np.array([np.linalg.norm(mat[k,:3])for k in range(3)])
  expected=np.c_[np.ones(len(loads)),loads]@mat
  err=expected+y['reaction']
  mixed=np.c_[np.ones(len(loads)),abs(loads)]@scale
  f=np.linalg.norm(err[:,:3],axis=1)/mixed
  m=np.linalg.norm(err[:,3:],axis=1)/(mixed*3161.)
  names=y['variables'].tolist();en={n:y['history'][:,names.index(n)]for n in names}
  measure=abs(en['ALLAE']/en['ALLIE'])
  for i,t in enumerate(y['step']):
   full.append(dict(job=j,step=t,inc=int(y['increment'][i]),time=float(y['time'][i]),q=loads[i,0],Mz_kNm=loads[i,1],**{'d'+c:err[i,k]for k,c in enumerate(['Fx_N','Fy_N','Fz_N','Mx_Nmm','My_Nmm','Mz_Nmm'])},forceRatio=f[i],momentRatio=m[i],artificialRatio=measure[i],contactArea_mm2=en['CAREA'][i],normal_N=en['CFNM'][i],tangent_N=en['CFSM'][i]))
  summary.append(dict(job=j,steps=len(set(y['step'])),increments=len(f),forceRatio=max(f),momentRatio=max(m),artificialRatio=max(measure),areaMin=min(en['CAREA']),areaMax=max(en['CAREA']),energyDrift=max(abs(en['ETOTAL']))/max(en['ALLIE'])))
  assert max(f)<1.e-4 and max(m)<.01 and max(measure)<.05,(j,max(f),max(m),max(measure))
 out.mkdir(parents=True,exist_ok=True)
 table(out/'equilibrium.csv',full);table(out/'equilibrium_envelope.csv',summary)
 return summary
if __name__=='__main__':
 for job in sys.argv[4:]:convert(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]),job)
