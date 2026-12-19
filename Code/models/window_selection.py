from pathlib import Path
import csv,hashlib,io,zipfile,json,shutil,sys,re,math
import numpy as np
def columns(f):
 with f.open(encoding="utf-8-sig",newline="")as stream:return list(csv.DictReader(stream))
def write(path,rows):
 with path.open("w",encoding="utf-8",newline="")as stream:
  wr=csv.DictWriter(stream,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
def load_records(inp):
 catalog=columns(inp/'record_index.csv')
 if (inp/'section_records.zip').exists(): archive=inp/'section_records.zip'
 else: archive=io.BytesIO(b''.join((inp/('section_records.zip.part'+str(k))).read_bytes()for k in range(1,5)))
 records=[]
 with zipfile.ZipFile(archive) as z:
  for r in catalog:
   a=np.load(io.BytesIO(z.read(r['member'])),allow_pickle=False)
   assert hashlib.sha256(a.astype('<f8',copy=False).tobytes()).hexdigest()==r['numeric_sha256']
   assert len(a)==int(r['samples']) and np.all(np.diff(a[:,0])>0)
   records.append(a[:,[0,2,3]]/[1.,1000.,1000.])
 return catalog,records
def select(inp,destination):
 catalog,records=load_records(inp/'loading/inputs')
 groups=sorted({q['dlc'] for q in catalog})
 destination.mkdir(parents=True,exist_ok=True)
 main=[];trace=[];scores=[];summaries=[]
 v=np.array([[np.mean(x[:,1]),np.mean(x[:,2]),np.ptp(x[:,1]),np.ptp(x[:,2]),np.corrcoef(x[:,1:].T)[0,1]] for x in records])
 assert np.isfinite(v).all() and len(groups)==7 and len(catalog)==342
 for ordinal,g in enumerate(groups,1):
  idx=[k for k,q in enumerate(catalog)if q['dlc']==g]
  h=v[idx,:];sd=h.std(axis=0);sd[sd==0]=1
  dist=np.linalg.norm((h[:,None,:]-h[None,:,:])/sd,axis=-1).sum(axis=1)
  winner=idx[int(np.argmin(dist))]
  for k,score in zip(idx,dist):
   scores.append(dict(dlc=g,member=catalog[k]['member'],key=catalog[k]['key'],mean_My_kNm=v[k,0],mean_Mz_kNm=v[k,1],range_My_kNm=v[k,2],range_Mz_kNm=v[k,3],correlation=v[k,4],sum_distance=score,selected=int(k==winner)))
  x=records[winner]
  dt=np.median(np.diff(x[:,0]));assert np.max(abs(np.diff(x[:,0])-dt))<1.e-6
  width=round(4/dt)+1
  assert abs((width-1)*dt-4)<1.e-6
  windows=np.lib.stride_tricks.sliding_window_view(x[:,1:],width,axis=0)
  objective=np.sum(np.ptp(windows,axis=2)/np.ptp(x[:,1:],axis=0),axis=1)
  start=int(np.argmax(objective));y=x[start:start+width]
  t=y[:,0];m=y[:,1:];scale=np.ptp(m,axis=0)
  assert np.all(scale>0)
  used={0,len(y)-1,*np.argmin(m,axis=0),*np.argmax(m,axis=0)}
  picks={}
  for limit in (9,17):
   while True:
    v0=sorted(used);fit=np.array([np.interp(t,t[v0],m[v0,col]) for col in range(2)]).T
    errs=(m-fit)/scale
    if len(used)>=limit:break
    choice=int(np.argmax(np.linalg.norm(errs,axis=1)))
    assert choice not in used;used.add(choice)
   picks[limit]=v0
   summaries.append(dict(dlc=g,knots=limit,nrecords=len(idx),record=catalog[winner]['key'],file=catalog[winner]['member'],start_s=t[0],end_s=t[-1],input_count=width,max_rel_My=max(abs(errs[:,0])),max_rel_Mz=max(abs(errs[:,1])),rms_My=np.mean(errs[:,0]**2)**.5,rms_Mz=np.mean(errs[:,1]**2)**.5,My_range_kNm=scale[0],Mz_range_kNm=scale[1],peak_abs_q=np.max(abs(y[:,1]))/33700.,peak_abs_Mz_kNm=np.max(abs(y[:,2])),rho=np.corrcoef(m.T)[0,1],score=objective[start]))
  for k,row in enumerate(y):
   trace.append(dict(dlc=g,member=catalog[winner]['member'],key=catalog[winner]['key'],frame=start+k+1,time_s=row[0],My_kNm=row[1],Mz_kNm=row[2],q=-row[1]/33700.,use9=int(k in picks[9]),use17=int(k in picks[17])))
  picks[81]=list(range(81))
  assert width==81
  for count in ([9,17,81]if ordinal==1 else [17]):
   sub=y[picks[count],:]
   label='D'+str(ordinal)+{9:'c',17:'',81:'d'}[count]
   last=np.zeros(2)
   for k,(ts,my,mz) in enumerate(sub):
    q=-my/33700.
    new=np.array([q,mz])
    parts=int(max(1,math.ceil(np.max(abs(new-last)/[.5,1000.]))))
    main.append(dict(case=label,dlc=g,vertex=k+1,record=catalog[winner]['member'],time_s=ts,My_kNm=my,Mz_kNm=mz,q=q,substeps=parts))
    last=new
 write(destination/'record_selection.csv',scores);write(destination/'window_samples.csv',trace)
 write(destination/'window_error.csv',summaries);write(destination/'vertices.csv',main)
 return main
if __name__=='__main__':
 select(Path(sys.argv[1]),Path(sys.argv[2]))
