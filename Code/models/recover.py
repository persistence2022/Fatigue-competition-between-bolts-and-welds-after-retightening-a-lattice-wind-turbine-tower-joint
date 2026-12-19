from pathlib import Path
import numpy as np
import csv,hashlib,json,sys,gzip,os
def cycles(Y,curves):
 ny,n=Y.shape
 out=np.zeros((len(curves),n),dtype=float);S=np.empty((ny,n))
 S[0]=Y[0];level=np.zeros(n,dtype=np.int32)
 def add(q,r,w):
  if not len(q):return
  for i,c in enumerate(curves):
   assert c["slopes"]==[3,5] and c["lower_range_MPa"][-1]==0
   t=c["lower_range_MPa"][0];a,b=c["log10A"]
   v=np.where(r>=t,r**3*10**(-a),r**5*10**(-b))
   out[i,q]+=np.where(r>=c["cutoff_MPa"],v,0)*w
 def push(q,z):
  if not len(q):return
  level[q]+=1;S[level[q],q]=z[q]
  while len(q):
   q=q[level[q]>=2]
   if not len(q):return
   t=level[q];x=S[t-2,q];y=S[t-1,q];new=S[t,q];old=np.abs(x-y)
   pick=np.abs(new-y)>=old
   q=q[pick];t=t[pick]
   half=(t==2)
   add(q,old[pick],np.where(half,.5,1.))
   S[0,q[half]]=y[pick][half]
   level[q]-=np.where(half,1,2).astype(np.int32)
   S[level[q],q]=new[pick]
 v=np.sign(np.diff(Y,axis=0)).astype(np.int8)
 for i in range(1,ny-1):
  z=v[i]==0; v[i,z]=v[i-1,z]
  push(np.flatnonzero((v[i]*v[i-1])<0),Y[i])
 push(np.flatnonzero(v[-1]!=0),Y[-1])
 for i in range(1,level.max()+1):
  q=np.flatnonzero(level>=i)
  add(q,abs(S[i,q]-S[i-1,q]),.5)
 return out

def stress(q,part,az,t=None):
 z=np.deg2rad(az);si=np.sin(z);co=np.cos(z)
 if part in ('main','side'):
  r=21.653 if part=='main' else 12.095
  return q[...,0,None]/(np.pi*r*r)+q[...,1,None]*si/(np.pi*r**3/4)-q[...,2,None]*co/(np.pi*r**3/4)
 g=q[...,0,None]*co**2+q[...,1,None]*si**2+2*q[...,2,None]*si*co
 return g*np.maximum(1.,t[:,None]/25.)**.2
def batch(arr,part,curves,az):
 u=arr['beam'][:,0:240] if part=='main' else arr['beam'][:,240:960] if part=='side' else arr[part]
 th=arr[part+'_thickness'] if part in ('DNV','IIW') else None
 span=max(1,27000//len(az));rates=np.empty((len(curves),u.shape[1],len(az)))
 for i in range(0,u.shape[1],span):
  y=stress(u[:,i:i+span],part,az,None if th is None else th[i:i+span])
  rates[:,i:i+span]=cycles(y.reshape(len(u),-1),curves).reshape(len(curves),-1,len(az))
 return rates
def digest(f):
 with open(f,'rb')as s:return hashlib.file_digest(s,'sha256').hexdigest()
def table(f,rows):
 with f.open('w',newline='',encoding='utf-8')as u:
  w=csv.DictWriter(u,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def extract(root,out,field,step):
 src=root/'histories';cfile=root/'intervention/kk_pair/sn/curves.json'
 cfg=root/'competition/config.json'
 curves=json.loads(cfile.read_bytes());names=json.loads(cfg.read_bytes())['old'];idn=names.index(field)
 zfile=src/(field+'.npz');out.mkdir(exist_ok=True,parents=True)
 lab=str(round(step*1e4))+'_'+field
 fp=out/(lab+'.json')
 cd=dict(files=[digest(p)for p in (zfile,cfile,cfg,Path(__file__))],step=step,python=sys.version,numpy=np.__version__)
 if fp.exists():
  reg=json.loads(fp.read_bytes())
  if reg['params']==cd and all((out/f).is_file() and h==digest(out/f) for f,h in reg['outputs'].items()):return
 z=np.load(zfile)
 qb=round(360/step)
 assert 360%2.5==0 and qb%144==0
 sub=qb//144;rows=[];byfile={}
 for pop in ('main','side','DNV','IIW'):
  shank=pop in ('main','side')
  angles=-180+np.arange(qb)*step if shank else np.linspace(-60,60,48*sub+1)
  labels=[pop+'_'+g for g in ('W3','F1','EC3')] if shank else ['weld_'+pop+'_sector']
  rates=batch(z,pop,[curves[nm if shank else 'weld']for nm in labels],angles)
  pairs=list(zip(labels,rates))
  if not shank:pairs.append(('weld_'+pop+'_normal',rates[0,:,24*sub:24*sub+1]))
  for channel,values in pairs:
   f=out/(lab+'_'+channel+'.bin')
   co=np.fromfile(root/'competition/data'/(channel+'.bin'),'<f8').reshape(7,-1)[idn]
   sample=values[:,::sub].ravel()
   assert sample.shape==co.shape
   diff=abs(co-sample);norm=diff/np.maximum(abs(co),max(np.max(co)*1e-12,1e-28))
   rec=dict(field=field,channel=channel,step=step,points=len(co),basePeak=co.max(),refinedPeak=values.max(),maxAbs=diff.max(),scaled=norm.max(),zeroMismatch=int(np.sum((co==0)!=(sample==0))))
   if norm.max()>1.e-7 or rec['zeroMismatch']>0:raise ArithmeticError(rec)
   rows.append(rec)
   values.astype('<f8',copy=False).tofile(f);byfile[f.name]=digest(f)
 f=out/(lab+'_grid.csv');table(f,rows);byfile[f.name]=digest(f)
 fp.write_text(json.dumps(dict(params=cd,outputs=byfile),indent=2),'utf-8')
 print(field,step,'completed',flush=True)
if __name__=='__main__':
 for tag in sys.argv[4:]:extract(Path(sys.argv[1]),Path(sys.argv[2]),tag,float(sys.argv[3]))
