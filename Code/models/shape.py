from pathlib import Path
from recover import table
from response import rows
import numpy as np,re,gzip,json,sys
def angles(dat,dest):
 values=re.findall(r'(?mi)^ +([^ .\n]+)\.(\d+)\s+([0-9.]+)\s+(NO|YES)',dat.read_text(errors='replace'))
 assert len(values)==len(set((i,e)for i,e,g,c in values))
 out=[dict(instance=i.upper(),element=int(e),angle_deg=float(g),adjusted=c=='YES')for i,e,g,c in values]
 dest.parent.mkdir(exist_ok=True,parents=True)
 table(dest,sorted(out,key=lambda r:(r['instance'],r['element'])))
def jacobians(xyz):
 signs=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]])
 result=[];scales=[]
 for point in np.vstack(([0,0,0],signs)):
  deriv=np.column_stack([signs[:,k]*np.prod(1+signs[:,np.arange(3)!=k]*point[np.arange(3)!=k],axis=1)/8 for k in range(3)])
  J=deriv.T@xyz
  raw=np.linalg.det(J)
  scaled=raw/np.prod(np.linalg.norm(J,axis=2),axis=1)
  result.append(raw);scales.append(scaled)
 return np.array(result),np.array(scales)
def inspect(base,out):
 source=base/'intervention/kk_pair'
 txt=gzip.decompress((source/'parent225.inp.gz').read_bytes()).decode('ascii').replace('\r','')
 reg=source/'reader/registry'
 geo=json.loads(gzip.decompress((reg/'registered_surface_sampling.json.gz').read_bytes()))
 open_nodes={int(x['node'])for x in rows(base/'intervention/patch_geometry.csv')}
 flags={(s['instance'],int(s['element'])):float(s['angle_deg'])for s in rows(base/'histories/shape_angles.csv')}
 result=[];all_keys=[];detail=[]
 for pt in txt.split('*Part, name=')[1:]:
  part=pt.split('\n')[0]
  if part.startswith('LS'):continue
  t=pt.split('*End Part')[0]
  n,e=t.split('*Element, type=C3D8R\n');q=e.split('*')[0]
  nodes=np.fromstring(n.split('*Node\n')[1].replace(',',' '),sep=' ').reshape(-1,4)
  el=np.fromstring(q.replace(',',' '),dtype=int,sep=' ').reshape(-1,9)
  coords=np.zeros((int(nodes[:,0].max())+1,3))
  coords[nodes[:,0].astype(int)]=nodes[:,1:]
  raw,scaled=jacobians(coords[el[:,1:]])
  assert raw[0].min()>0
  for inst in [s.split(',')[0].upper()for s in txt.split('*Instance, name=')[1:]if s.startswith(part)]:
   flag=np.isin(el[:,0],np.array([e for (st,e) in flags if st==inst],dtype=int))
   all_keys.append(int(flag.sum()))
   masks={'all':np.ones(len(el),bool)}
   if inst=='TZ0913-2-RAD-2':masks['contact']=np.any(np.isin(el[:,1:],list(open_nodes)),axis=1)
   if not inst.startswith('JDB'):
    points=[p for p in geo['points']if p['instance']==inst and p['fraction_t']in (.5,1.5)and p['status']=='verified_exterior_Q1_face']
    for label,pick in [('DNV',points),('TC1-18', [p for p in points if p['hotspot']=='TC1-18' and p['station']==0])]:
     if not pick:continue
     support_nodes=set(n for p in pick for n in p['node_labels'])
     masks[label]=np.any(np.isin(el[:,1:],list(support_nodes)),axis=1)
     masks[label+'_faces']=np.isin(el[:,0],[int(p['element'])for p in pick])
     if label=='TC1-18':
      for i in np.flatnonzero(masks[label]):
       detail.append(dict(instance=inst,element=el[i,0],containsPoint=int(masks[label+'_faces'][i]),shapeFlag=int(flag[i]),det=raw[0,i],minimumScaled=scaled[:,i].min()))
   for tag,mask in masks.items():
    result.append(dict(instance=inst,subset=tag,count=int(mask.sum()),flagged=int(flag[mask].sum()),det_min=raw[0,mask].min(),minScaledCentre=scaled[0,mask].min(),minScaledCorner=scaled[1:,mask].min(),nonpositive_corner=int(np.sum(scaled[1:,mask].min(0)<=0))))
 assert len(flags)==sum(all_keys)
 out.mkdir(exist_ok=True,parents=True)
 table(out/'element_shapes.csv',result);table(out/'toe_support.csv',detail)
 return result
if __name__=='__main__':
 for rec in inspect(Path(sys.argv[1]),Path(sys.argv[2])):
  if rec['subset']in ['TC1-18','contact']:print(rec)
