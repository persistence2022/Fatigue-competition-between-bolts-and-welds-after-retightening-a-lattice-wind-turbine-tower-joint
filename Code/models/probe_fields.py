from pathlib import Path
import sys,json,numpy as np,hashlib,csv
from recover import stress,cycles,table,digest
from response import index,rows
from collections import defaultdict
def orient(kind):
 return np.arange(-3600,3600)*.05 if kind!='DNV' else np.arange(-1200,1201)*.05
def paired(base,name):
 ix,iw,keys=index(base)
 def convert(a,y):return dict(beam=a['beam'][y][:,ix][:,:,[0,3,4]],DNV=a['weld'][y][:,iw])
 if name=='single':
  k=base/'intervention/kk_pair'
  with np.load(k/'kkAB_fields.npz')as ab:hold=convert(ab,slice(15,24))
  with np.load(k/'kkRplus_fields.npz')as r:
   adj=convert(r,slice(0,5));probe=convert(r,slice(4,13))
 else:
  args={'full':('hold','retighten'),'fine':('fineH','fineR'),'mesh':('meshH','meshR'),'slip':('slipH','slipR'),'coupled':('coupledH','coupledR'),'solid':('solidH','solidR'),'basis':('basisH','basisR'),'tight':('tightH','tightR')}
  h,r=[np.load(base/('response/'+f+'.npz')) for f in args[name]]
  ix=np.where(np.char.startswith(h['step'],'TEST1_'))[0];ir=np.where(np.char.startswith(r['step'],'TEST1_'))[0]
  assert np.array_equal(ix-ix[0],ir-ir[0])
  assert np.array_equal(h['step'][ix],r['step'][ir]) and np.allclose(h['time'][ix],r['time'][ir],rtol=0.,atol=2.e-13)
  assert r['step'][ir[0]-1]=='LOCK'
  hold={};adj={};probe={}
  for lab in ('beam','DNV'):
   pre=h[lab][ix[0]-1:ix[0]] if ix[0] else np.load(base/'response/hold.npz')[lab][15:16]
   hold[lab]=np.concatenate((pre,h[lab][ix]))
   adj[lab]=r[lab][:ir[0]];probe[lab]=r[lab][ir[0]-1:ir[-1]+1]
   assert np.array_equal(adj[lab][-1],probe[lab][0])
 prior=dict(np.load(base/'histories/W225.npz'))
 return [prior,hold,adj,probe],keys
def pathdata(V,pop,ids,ang):
 key='DNV' if pop=='DNV' else 'beam';ids=np.asarray(ids,dtype=int)
 th=V[0]['DNV_thickness'][ids] if key=='DNV' else None
 def proc(q):
  x=q[key][:,ids+(240 if pop=='side' else 0)]
  return stress(x,pop,ang,th).reshape(len(x),-1)
 h,a,r=[proc(t)for t in V[1:]]
 return h,np.vstack((h[:1],a)),r
def states(h,a,r):
 c=np.r_[a,r[1:]]
 z=np.r_[c,r]
 return [h,r,a,c,z,np.r_[z,r],np.r_[h,h],np.r_[h,h,h],np.r_[z,r,r]]
def joined(V,pop,ids,angles,cs):
 from range_enclosure import periodic_series
 a=pathdata(V,pop,ids,angles)
 values=states(*a)+[periodic_series(a[0]),periodic_series(a[2])]
 return np.stack([cycles(Y,cs) for Y in values],axis=1).reshape(len(cs),11,len(ids),len(angles))
def coefficients(out,tag,part,co):
 return out/(tag+'_'+part+'_'+co+'.npy')
def readFile(out,tag,part,co):
 return np.load(coefficients(out,tag,part,co),mmap_mode='r')
def build(base,out,tag):
 out.mkdir(exist_ok=True,parents=True)
 d=base/'intervention/kk_pair'
 cf=d/'sn/curves.json'
 curves=json.loads(cf.read_bytes())
 if tag=='single':dep=[d/(k+'_fields.npz')for k in ['kkAB','kkRplus']]
 else:
  stems={'full':['hold','retighten'],'fine':['hold','fineH','fineR'],'mesh':['meshH','meshR'],'slip':['slipH','slipR'],'coupled':['coupledH','coupledR'],'solid':['solidH','solidR'],'basis':['hold','basisH','basisR'],'tight':['hold','tightH','tightR']}
  dep=[base/'response'/(k+'.npz')for k in stems[tag]]
 deps=dep+[cf,d/'kkAB_beam_keys.csv',d/'kkAB_weld_keys.csv',base/'competition/data/weld_DNV_normal.keys.gz',base/'histories/W225.npz']+[Path(__file__).parent/k for k in ('recover.py','response.py','probe_fields.py','range_enclosure.py')]
 stamp={'dependencies':[digest(p)for p in deps],'python':sys.version,'numpy':np.__version__}
 fp=out/(tag+'_manifest.json')
 if fp.exists():
  cfg=json.loads(fp.read_bytes())
  if cfg['stamp']==stamp and all((out/k).is_file() and digest(out/k)==v for k,v in cfg['files'].items()):return
 V,names=paired(base,tag);files={};diag=[]
 for pop,count in [('main',240),('side',720),('DNV',1396)]:
  angles=orient(pop)
  codes=['W3','F1','EC3'] if pop!='DNV' else ['weld']
  cs=[curves[pop+'_'+k if pop!='DNV' else k]for k in codes]
  dest=[coefficients(out,tag,pop,c)for c in codes]
  val=[np.lib.format.open_memmap(f,mode='w+',dtype=np.float64,shape=(11,count,len(angles)))for f in dest]
  span=max(1,45000//len(angles))
  for k in range(0,count,span):
   indices=np.arange(k,min(k+span,count))
   rate=joined(V,pop,indices,angles,cs)
   assert np.isfinite(rate).all() and rate.min()>=0
   for q,v in enumerate(val):v[:,k:k+len(indices)]=rate[q]
  for k,(v,f) in enumerate(zip(val,dest)):
   v.flush();files[f.name]=digest(f)
   for arm,first,second,third in [('H',v[0],v[6],v[7]),('R',v[3],v[4],v[5]),('R_later',v[4],v[5],v[8])]:
    r1=second-first;r2=third-second
    assert r1.min()>-1.e-18 and r2.min()>-1.e-18
    delta=abs(r2-r1)
    cyclic=v[9 if arm=='H' else 10]
    err=abs(cyclic-r2)
    allowance=128*np.finfo('f8').eps*np.maximum(abs(third),abs(second))+1.e-30
    beyond=int((err>allowance).sum())
    assert beyond==0,(tag,pop,codes[k],arm,beyond,err.max(),np.max(err/allowance))
    diag.append(dict(case=tag,channel=pop,curve=codes[k],arm=arm,points=r1.size,peakRate=r1.max(),negativeCount=int(np.sum(r1<0)),absolute=delta.max(),relative=delta.max()/max(r1.max(),1.e-40),cyclicMax=cyclic.max(),cyclicDifference=err.max(),cyclicScaled=np.max(err/allowance),cyclicNonzeroRoundedZero=int(np.sum((r2==0)&(cyclic>0)))))
   if tag=='single':
    labels=[pop+'_'+codes[k]] if pop!='DNV' else ['weld_DNV_sector','weld_DNV_normal']
    for label in labels:
     path=base/'intervention/kk_pair/sn'/(label+'_damage_f64.bin')
     if not path.exists():continue
     slab=v[:,:,1200:1201] if label.endswith('normal') else v[:,:,::50]
     g=np.fromfile(path,'<f8').reshape(5,-1)
     for case,q in [(0,0),(1,1),(2,2),(3,3)]:
      f0=g[q];f1=slab[case].ravel()
      assert np.max(abs(f0-f1))<max(1.e-19,f0.max()*1.e-10),(label,case,q,f0.max(),f1.max())
  del v,val
  print(tag,pop,'ready',flush=True)
 log=out/(tag+'_increments.csv');table(log,diag)
 files[log.name]=digest(log);fp.write_text(json.dumps(dict(stamp=stamp,files=files)),'utf8')
if __name__=='__main__':
 for tag in sys.argv[3:]:build(Path(sys.argv[1]),Path(sys.argv[2]),tag)
