from probe_fields import *
from envelopes import D,real,Envelope,intervals,roots,peak,span,count
import math,bisect,itertools
def record(data,rule):
 p,h,r,adj,joined,r2,r3,h2,h3,r4,steadyH,steadyR=data
 if rule=='finite':return p,h,joined,h,r,1
 if rule=='separate':return p,h,r+adj,h,r,1
 if rule=='without':return p,h,r,h,r,1
 assert rule=='replay'
 uh=h2-h;ur=r3-r2
 assert min(uh.min(),ur.min())>=-1.e-18
 return p,h2,r2,steadyH,steadyR,2
def griddata(base,rates,cards,tag,curve,view,stride,names):
 pieces=[];sizes=[];labels=[];ids=[];angs=[]
 for pop in ['main','side','DNV']:
  weld=pop=='DNV';sl=slice(None,None,stride)
  if weld and view=='normal':sl=slice(1200,1201)
  c=curve if not weld else 'weld'
  a=readFile(cards,tag,pop,c)[:,:,sl]
  angles=orient(pop)[sl]
  ch=pop+'_'+curve if not weld else 'weld_DNV_sector'
  p=np.fromfile(rates/('500_W225_'+ch+'.bin'),'<f8').reshape(a.shape[1],-1)[:,sl]
  pieces.append((p,a));sizes.append(p.size)
  labels.extend([k[0]+'/'+str(k[1]) for k in names] if weld else [('M' if pop=='main'else'S')+str(t//10+1).zfill(2)+'/'+str(t+1)for t in range(len(p))])
  angs.append(angles)
 raw=np.empty((12,sum(sizes)));j=0
 for p,a in pieces:
  raw[0,j:j+p.size]=p.ravel()
  for i,v in enumerate(a):raw[i+1,j:j+p.size]=v.ravel()
  j+=p.size
 m=len(angs[0]);w=len(angs[-1])
 def key(i):
  if i<960*m:return labels[i//m]+'/'+str(round(angs[0][i%m],6))
  k=i-960*m
  return labels[960+k//w]+'/'+str(round(angs[2][k%w],6))
 return raw,key,m
def localdata(V,names,curves,picks,curve,step,closed=False):
 z=[];lbl=[]
 for target,span0 in picks.items():
  name,num=target.split('/');num=int(num)
  if name.startswith('M') or name.startswith('S'):
   pop='main'if name.startswith('M')else'side';k=num-1
   co=curves[pop+'_'+curve];arr=V[0]['beam'][:,k+(240 if pop=='side'else 0)]
   t=None
  else:
   pop='DNV';k=names.index([name,num]);co=curves['weld'];arr=V[0]['DNV'][:,k]
   t=V[0]['DNV_thickness'][k]
  low,high=span0
  x=np.arange(round(low/step),round(high/step)+1,dtype=float)*step
  if pop=='DNV':x=x[(x>=-60)&(x<=60)]
  for off in range(0,len(x),12000):
   a=x[off:off+12000];th=None if t is None else np.array([t])
   seq=stress(arr[:,None],pop,a,th)[:,0,:]
   if closed:
    from range_enclosure import periodic_series
    seq=periodic_series(seq)
   p=cycles(seq,[co])
   y=joined(V,pop,[k],a,[co])[0,:,0]
   z.append(np.vstack((p,y)));lbl.extend([target+'/'+str(round(s,7))for s in a])
 return np.hstack(z),lbl
def targets(hulls,keys,view):
 picks=defaultdict(list)
 for pt in set([q[4] for h in hulls.values()for q in h.segs]+keys):
  name,a=pt.rsplit('/',1)
  if view=='normal' and name[:1]not in ('M','S'):continue
  picks[name].append(float(a))
 return {n:(round(min(v)-.08,5),round(max(v)+.08,5))for n,v in sorted(picks.items())}
def extend(raw,key,old_size,extra,labels):
 def lab(i):return key(i)if i<old_size else labels[i-old_size]
 return np.concatenate((raw,extra),axis=1),lab
def mask_for(m,N,labels):
 code=np.full(N,3,dtype=np.int8)
 code[:240*m]=1;code[30*m:40*m]=0
 code[240*m:960*m]=2
 if labels:
  code[-len(labels):]=np.array([0 if k.startswith('M04/')else 1 if k.startswith('M')else 2 if k.startswith('S')else 3 for k in labels])
 return code
def integer(age,limit):
 return str(int(age)) if age<limit else ''
def compact(p,b,v,prior):
 r1=np.max(v/(1-b))
 upper=1/r1
 indices=np.flatnonzero((p>0)&(b+p*float(prior)>=1.-1.e-8)|(v>0)&(1-b-p*float(prior)<=v*upper+1.e-8))
 if not len(indices):raise ValueError('no candidates')
 return indices
def solve(data,key,group,mode):
 p,hb,rb,hu,ru,m=record(data,mode)
 pp=1/real(p.max())
 fresh=p.copy();fresh[group==0]=0.
 arms={}
 for arm,r,b,v in [('H',p,hb,hu),('R',p,rb,ru),('V',fresh,hb,hu),('C',fresh,rb,ru)]:
  ix=compact(r,b,v,pp)
  arms[arm]=Envelope(r[ix],b[ix],v[ix],m,pp,lambda i:key(ix[i]))
 return pp,key(int(p.argmax())),arms
def stat(d,prior,prior_id,hulls):
 H,R,V,C=[hulls[a]for a in 'HRVC']
 g,te=peak(C,[H,R]);v,tv=peak(C,[V])
 angles=dict(**d,prior_end=str(prior),prior_id=prior_id,maxNet_ppm=float((g-1)*1000000),atNet=str(te),netH=str(H.value(te)[0]),netR=str(R.value(te)[0]),netC=str(C.value(te)[0]),maxCV_ppm=float((v-1)*1000000),atCV=str(tv))
 for name,h in hulls.items():
  angles[name+'_end']=str(h.end);angles[name+'_last']=h.segs[-1][4]
  angles[name+'_initial_control']=h.endkey
  angles[name+'_count']=int(math.ceil(h.end))-1
  ft=next((v[0]for v in h.segs if v[4].startswith('M04/')),None)
  angles[name+'_to04']=str(ft)if ft is not None else None
 for label,X,Y,u in [('RHbelow',H,R,1),('RHabove',R,H,1),('CR10',C,R,1.1),('CH10',C,H,1.1),('VH10',V,H,1.1)]:
  pts=intervals(X,Y,D(str(u)))
  angles[label+'_left']=str(pts[0][0])if pts else None;angles[label+'_right']=str(pts[-1][1])if pts else None
  angles[label+'_integers']=span(pts);angles[label+'_total']=count(pts);angles[label+'_parts']=len(pts)
 angles['crossings']='|'.join(str(h)for h in roots(H,R))
 return angles
def cases(d,prior,hulls,ages):
 result=[]
 for n in ages:
  vals=dict(**d,n=n,prior=float(D(n)/prior),survival=int(n<prior))
  for name,h in hulls.items():
   v,k=h.value(D(n)) if n<h.end else (None,None)
   vals[name]=v;vals[name+'_point']=k
  for a,b in ['RH','VH','CR','CH','CV']:
   good=vals[a] is not None and vals[b] is not None
   ratio=vals[a]/vals[b] if good else None
   vals[a+b]=float(ratio)if good else None
   vals[a+b+'_ppm']=float((ratio-1)*1000000)if good else None
  for k in hulls:vals[k]=float(vals[k]) if vals[k] is not None else None
  result.append(vals)
 return result
def segments(d,hulls):
 for arm,h in hulls.items():
  for l,r,s,a,k in h.segs:yield dict(**d,arm=arm,low=str(l),high=str(r),rate=str(s),intercept=str(a),point=k)
def select(data,codes,modes):
 pp=float(1./data[0].max())
 ix={int(data[0].argmax())}
 for mode in modes:
  p,hb,rb,hu,ru,m=record(data,mode)
  fresh=p.copy();fresh[codes==0]=0.
  for r,b,v in [(p,hb,hu),(p,rb,ru),(fresh,hb,hu),(fresh,rb,ru)]:
   ix.update(compact(r,b,v,pp).tolist())
 return np.array(sorted(ix))
def build_all(base,rates,cards,tag,out,chosen=('W3','F1','EC3'),closed=False):
 out.mkdir(exist_ok=True,parents=True)
 curves=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
 V,names=paired(base,tag);summary=[];values=[];segs=[];parts=[]
 ages=[0,43500,44000,*range(44517,44526)]
 variant='closed' if closed else tag
 if closed:ages=[0,43500,*range(43968,43975),44000]
 for curve in chosen:
  for view in ('normal','sector'):
   regs=[50,25,10,5,2,1]if tag in ['full','single','fine']else [1]
   for stride in regs:
    modes=['finite','replay']
    if curve=='W3' and stride==1:modes+=['separate','without']
    raw,lab,m=griddata(base,rates,cards,tag,curve,view,stride,names)
    group=mask_for(m,raw.shape[1],[])
    pick=select(raw,group,modes)
    g=group[pick];key0=[lab(i)for i in pick]
    mat=raw[:,pick]
    del raw,group
    for mode in modes:
     previous={}
     for micro in ([0,.001,.0001]if stride==1 else [0]):
      if micro==0 or not previous:probes=mat;keys=key0;codes=g
      else:
       ad,labels=localdata(V,names,curves,previous,curve,micro,closed)
       codes=np.r_[g,mask_for(0,len(labels),labels)]
       probes=np.concatenate([mat,ad],axis=1)
       keys=key0+labels
      pp,k,hulls=solve(probes,keys.__getitem__,codes,mode)
      if micro==0 and stride==1:
       previous=targets(hulls,[k]+[h.endkey for h in hulls.values()if h.end<pp],view)
       for target,(a,b) in previous.items():parts.append(dict(case=variant,curve=curve,view=view,rule=mode,section=target,lo=a,hi=b))
      d=dict(case=variant,curve=curve,view=view,rule=mode,grid=stride*.05,local=micro)
      report=stat(d,pp,k,hulls);summary.append(report)
      values.extend(cases(d,pp,hulls,ages))
      if micro==.0001:
       segs.extend(segments(d,hulls))
       print(tag,curve,view,mode,round(float(pp),6),report['RHbelow_integers'],report['CR10_integers'],report['CH10_integers'],round(report['maxNet_ppm'],5),flush=True)
      del probes,keys,codes
    del mat,g,pick
 for name,rows0 in [('boundaries',summary),('actions',values),('segments',segs),('directions',parts)]:
  table(out/(variant+'_'+name+'.csv'),rows0)
if __name__=='__main__':
 for t in sys.argv[5:]:build_all(*[Path(sys.argv[k])for k in range(1,4)],t,Path(sys.argv[4]))
