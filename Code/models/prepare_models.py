from pathlib import Path
import json,sys,math,re,csv,gzip,itertools,hashlib
from window_selection import columns,write
def blocks(text):
 return {t.split(',')[0]:'*Step, name='+t for t in text.split('*Step, name=')[1:]}
def replace_step(x,n):
 return re.sub(r'(?m)^\*Static\n[^\n]+','*Static\n'+str(1./n)+', 1., 1e-07, '+str(1./n),x)
def compact(text):
 return text.replace('*Output, field, number interval=1, time marks=NO\n*Element Output, directions=YES\nS\n','')
def prescribed(s):
 m={}
 for l in s.splitlines():
  if l.startswith('_PickedSet')and len(l.split(','))==3:
   name,k,v=l.split(',');m[(name,int(k))]=m.get((name,int(k)),0.)+float(v)
 assert len(m)==30
 return m
def stricter(x):
 control='*Controls, parameters=FIELD\n5.e-7, 1.e-5\n'
 block=re.sub(r'(?m)(^\*Static\n[^\n]+\n)',r'\g<1>'+control,x)
 assert block.count(control)==block.count('*Step, name=') and block.replace(control,'')==x
 return block
def prepare(base,vertices,out):
 out.mkdir(exist_ok=True,parents=True)
 src=base/'intervention/kk_pair';A=compact((src/'kkAB.inp').read_text('ascii'));R=compact((src/'kkRplus.inp').read_text('ascii'))
 A=A[:A.index('*Step, name=TEST2_07')]
 U=blocks(A);V=blocks(R)
 f=list(U.values())[-3:]
 zero=prescribed(f[-1]);stress=prescribed(f[0]);neg=prescribed(f[1])
 bending={k:4*(stress[k]-v)for k,v in zero.items()}
 assert max(abs(zero[k]-.25*bending[k]-neg[k])for k in zero)<1e-7
 co=columns(base/'loading/inputs/torsion_influence.csv')
 tor={(q['region'],int(q['abaqus_local_dof'])):float(q['native_load_per_Mz_kNm'])for q in co}
 assert len(tor)==20 and set(tor)<=set(zero)
 def native(q,m):
  return {k:z+q*bending[k]+m*tor.get(k,0.)for k,z in zero.items()}
 def step(name,q,m,n):
  y=replace_step(f[-1],n).replace('TEST1_06',name)
  field=native(q,m)
  s=y[:y.index('** LOADS')]+'*Cload, op=NEW\n'+''.join('%s, %d, %.16g\n'%(k[0],k[1],a)for k,a in field.items())+y[y.index('** OUTPUT REQUESTS'):]
  assert max(abs(prescribed(s)[k]-z)/max(abs(z),1)for k,z in field.items())<1.e-12
  s=s.replace('*Restart, write, overlay, frequency=1','*Restart, write, frequency=0')
  return s
 items=[]
 def save(tag,text,old):
  assert text.count('*Step,')==text.count('*End Step')
  b=text.encode('ascii');path=out/(tag+'.inp')
  if path.exists():assert path.read_text('ascii')==text
  else:path.write_bytes(b)
  items.append(dict(job=tag,oldjob=old,steps=text.count('*Step,'),sha256=hashlib.sha256(b).hexdigest()))
 def head(k,n):return '*Heading\nJoint response to a prescribed two-component load path\n*Restart, read, step='+str(k)+', inc='+str(n)+', end step\n'
 save('hold',A,'p225');save('retighten',R,'hold')
 fine=''.join(replace_step(z,k)for z,k in zip(f,[4,8,4]))
 save('fineH',head(7,4)+fine,'hold')
 save('fineR',head(7,4)+replace_step(V['ADJUST'],8)+V['LOCK']+fine,'hold')
 save('tightH',head(7,4)+stricter(''.join(f)),'hold')
 save('tightR',head(7,4)+stricter(''.join(V.values())),'hold')
 rows=columns(vertices);influence=[];verification=[]
 cycle=[a for a in rows if a['case']=='D2']
 assert len(cycle)==17
 dx=abs(float(cycle[0]['q'])-float(cycle[-1]['q']))
 dy=abs(float(cycle[0]['Mz_kNm'])-float(cycle[-1]['Mz_kNm']))
 m=math.ceil(max(dx/.5,dy/1000.))
 assert m==8
 for k in range(3):
  for i,y in enumerate(cycle):
   delta=m if k and not i else int(y['substeps'])
   rows.append(dict(y,case='D2p',vertex=17*k+i+1,substeps=delta))
 for (region,k),v in zero.items():
  influence.append(dict(region=region,dof=k,permanent=v,per_q=bending[(region,k)],per_torsion_kNm=tor.get((region,k),0),unit='N' if k<4 else 'N mm'))
 for case,g in itertools.groupby(rows,key=lambda r:r['case']):
  g=list(g)
  chunk=''.join(step('PATH_%02d'%int(r['vertex']),float(r['q']),float(r['Mz_kNm']),int(r['substeps']))for r in g)
  for r in g:
   assert abs(float(r['q'])+float(r['My_kNm'])/33700.)<1e-11
  save(case+'H',head(7,4)+chunk,'hold');save(case+'R',head(9,1)+chunk,'retighten')
 write(out/'influence.csv',influence);write(out/'models.csv',items)
if __name__=='__main__':prepare(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]))
