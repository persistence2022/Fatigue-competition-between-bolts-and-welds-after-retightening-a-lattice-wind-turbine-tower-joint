from pathlib import Path
import numpy as np,json,re,sys,gzip
from recover import table
from shape import jacobians
def frame():
 s=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]])
 return np.array([np.column_stack([s[:,j]*np.prod(1+s[:,np.arange(3)!=j]*p[np.arange(3)!=j],axis=1)/8 for j in range(3)]) for p in np.vstack(([0,0,0],s))])
def metric(b,cell):
 j=np.einsum('pnt,enc->petc',b,cell,optimize=True)
 cross=np.cross(np.roll(j,-1,axis=2),np.roll(j,1,axis=2))
 normsq=np.sum(j*j,axis=3)
 prod=np.prod(normsq,axis=2)**.5
 s=np.sum(cross[:,:,0]*j[:,:,0],axis=2)/prod
 grad=cross/prod[:,:,None,None]-s[:,:,None,None]*j/normsq[:,:,:,None]
 return s,grad
def tune(nodes,elements):
 n=nodes.copy();els=elements[:,1:]
 raw,scaled=jacobians(nodes[els])
 failed=np.flatnonzero(scaled.min(0)<=0);assert len(failed)>0
 ids=np.unique(els[failed])
 touch=np.any(np.isin(els,ids),axis=1);cell=els[touch]
 faces=np.array([[0,1,2,3],[4,5,6,7],[0,1,5,4],[1,2,6,5],[2,3,7,6],[3,0,4,7]])
 every=cell[:,faces].reshape(-1,4);hit=np.any(np.isin(every,ids),axis=1)
 _,freq=np.unique(np.sort(every[hit],axis=1),return_counts=True,axis=0)
 assert np.all(freq==2)
 b=frame();idx=np.full(len(n),len(ids),dtype=int);idx[ids]=np.arange(len(ids))
 belongs=idx[cell];orig=nodes[ids].copy()
 def objective(x):
  n[ids]=x
  a,g=metric(b,n[cell]);target=np.maximum(.21,np.minimum(.6,scaled[:,touch])-.02)
  gap=np.minimum(a-target,0)
  val=np.sum(gap**2)/2
  force=np.einsum('pe,petc,pnt->enc',gap,g,b,optimize=True)
  dx=np.zeros((len(ids)+1,3))
  np.add.at(dx,belongs,force)
  alpha=2.e-4
  return val+alpha*np.sum((x-orig)**2)/2,dx[:-1]+alpha*(x-orig),a
 x=orig.copy();energy,dx,old=objective(x);assert np.allclose(old,scaled[:,touch],rtol=0,atol=1e-10)
 i,j=np.unravel_index(np.argmax(abs(dx)),dx.shape);q=np.zeros_like(x);q[i,j]=1.e-6
 assert abs((objective(x+q)[0]-objective(x-q)[0])/2.e-6-dx[i,j])<1.e-6
 step=.5
 for rounds in range(360):
  test=x-step*dx;new,grad,s=objective(test)
  if new<energy:
   x=test;energy=new;dx=grad;step=min(10.,step*1.12)
   if s.min()>.185 and rounds>=30:break
  else:step*=.45
 n[ids]=x
 _,after=jacobians(n[els])
 print('changed',len(ids),len(cell),'initial',scaled.min(),'new',after.min(),'local',after[:,touch].min(),'shift',np.linalg.norm(x-orig,axis=1).max(),'iterations',rounds,flush=True)
 assert np.all(after>0)
 diff=[dict(node=int(e),**{k:a for k,a in zip(['x','y','z','xt','yt','zt'],[*nodes[e],*n[e]])},change_mm=np.linalg.norm(nodes[e]-n[e]))for e in ids]
 return n,ids,diff
def smooth(src,out):
 head='*Part, name=TZ0913\n';prefix,t=src.split(head)
 part,end=t.split('*End Part',1)
 nodes,e=part.split('*Element, type=C3D8R\n')
 hdr,vals=nodes.split('*Node\n')
 raw=np.fromstring(vals.replace(',',' '),sep=' ').reshape(-1,4)
 el=np.fromstring(e.split('*')[0].replace(',',' '),sep=' ',dtype=int).reshape(-1,9)
 n=np.zeros((int(raw[:,0].max())+1,3));n[raw[:,0].astype(int)]=raw[:,1:]
 c,idx,diff=tune(n,el)
 table(out/'interior_nodes.csv',diff)
 ids=set(idx)
 def shift(q):
  k=int(q.split(',')[0])
  return q if k not in ids else str(k)+', '+', '.join('%.14g'%v for v in c[k])
 updated='\n'.join(map(shift,vals.splitlines()))+'\n'
 return prefix+head+hdr+'*Node\n'+updated+'*Element, type=C3D8R\n'+e+'*End Part'+end
def prepare(base,out,tag='solid'):
 source=gzip.decompress((base/'intervention/kk_pair/parent225.inp.gz').read_bytes()).decode('ascii').replace('\r','')
 s=smooth(source,out)
 if tag=='coupled':
  from subdivide import section
  rec=[]
  for key,act in [('LS1','XGLS'),('LS2','BOLT')]:s=section(s,key,act,rec)
 s,k=re.subn(r'\*\* OUTPUT REQUESTS\n.*?\*End Step',r'*Restart, write, frequency=0\n*Output, field, frequency=0\n*Output, history, frequency=0\n*End Step',s,flags=re.DOTALL)
 assert k==4
 if tag=='coupled':
  saved,tail=s.rsplit('*Restart, write, frequency=0',1)
  s=saved+'*Restart, write, overlay, frequency=1'+tail
 h=(out/'hold.inp').read_text('ascii');s+=h[h.index('*Step, name=HIST_01'):]
 (out/(tag+'H.inp')).write_bytes(s.encode('ascii'))
 (out/(tag+'R.inp')).write_bytes((out/'retighten.inp').read_bytes())
if __name__=='__main__':prepare(Path(sys.argv[1]),Path(sys.argv[2]),*sys.argv[3:])
