from actions import *
import csv
def separate(data,lab,m,view,curve,V,cs,names):
 marks={};ids=set();ranges=[(30*m,40*m),(0,30*m),(40*m,240*m),(240*m,960*m),(960*m,data.shape[1])]
 for u,w in ranges:
  x=data[:,u:w]
  for idx in (0,1,2,3,4):
   ids.add(u+int(np.argmax(x[idx])))
  for p,b,r in [(x[0],x[1],x[1]),(x[0],x[4],x[2])]:
   for n in [0,43500,44000,44519,44520,44521,44524]:
    rem=1-n*p-b
    if np.min(rem)<=0 or r.max()<=0:continue
    ids.add(u+int(np.argmax(r/rem)))
 for i in ids:
  key,a=lab(i).rsplit('/',1);a=float(a)
  if view=='normal' and key[:1]not in ('M','S'):continue
  marks.setdefault(key,[]).append(a)
 parts=[];labels=[]
 for k,angles in marks.items():
  active=[]
  for theta in sorted(set(angles)):
   if active and theta<active[-1][1]+.1:active[-1][1]=theta+.08
   else:active.append([theta-.08,theta+.08])
  for a,b in active:
   ad,keys=localdata(V,names,cs,{k:(a,b)},curve,.0001)
   parts.append(ad);labels.extend(keys)
 return np.hstack(parts),labels
def horizon(p,b,u,n,m):
 rem=1.-b-n*p
 if rem.min()<=0:return None,int(rem.argmin())
 if u.max()<=0:return np.inf,None
 j=int(np.argmax(u/rem))
 return m+float(rem[j]/u[j]),j
def passes(q,t):return q is not None and q>t
def verify_actions(data,code,key,rows0,view,curve,err):
 for rule in ['finite','replay']:
  p,b0,b1,u0,u1,m=record(data,rule);prior=p.max()
  clean=(code==0)
  checks=[q for q in rows0 if q['curve']==curve and q['view']==view and q['rule']==rule and float(q['local'])==.0001]
  for arm,prefix,rate,clear in [('H',b0,u0,False),('R',b1,u1,False),('V',b0,u0,True),('C',b1,u1,True)]:
   px=np.where(clean,0,p)if clear else p
   good=rate>0;eligible=(1-prefix)[good];delta=px[good];u=rate[good]
   for row in checks:
    age=int(row['n']);expected=float(row[arm])if row[arm]else None
    if age*prior>=1 or np.max(age*px+prefix)>=1:got=None
    else:got=m+np.min((eligible-age*delta)/u)
    assert (got is None)==(expected is None)
    if got is not None:
     e=abs(got/expected-1);assert e<1.e-7,(arm,age,view,curve,rule,e)
     err.append(e)
def solve_groups(base,rates,cards,events,tag,out):
 out.mkdir(exist_ok=True,parents=True)
 V,names=paired(base,tag);cs=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
 tests=rows(events/(tag+'_actions.csv'))
 limits=[];populations=[];exclusions=[];recovery=[];expense=[];channels=[];err=[]
 for curve in ['W3','F1','EC3']:
  for view in ['normal','sector']:
   raw,key,m=griddata(base,rates,cards,tag,curve,view,1,names)
   points,ids=separate(raw,key,m,view,curve,V,cs,names)
   ext,name=extend(raw,key,raw.shape[1],points,ids)
   del raw
   codes=mask_for(m,ext.shape[1],ids)
   verify_actions(ext,codes,name,tests,view,curve,err)
   detail={'bolt':curve,'weld':'DNV_'+view}
   p,h,r,a,joined=ext[:5];limit=1/p.max()
   grp={k:np.flatnonzero(codes==k)for k in range(4)}
   for cat,x0 in [('04',grp[0]),('other',grp[1]),('main',np.r_[grp[0],grp[1]]),('side',grp[2]),('weld',grp[3])]:
    event=dict(**detail,group=cat)
    for title,s in [('prior',p),('hold',h),('operation',a),('retightened',r),('joined',joined)]:
     u=x0[s[x0].argmax()];event[title]=s[u];event[title+'_point']=name(u)
    channels.append(event)
   for arm,prefix,rate in [('H',h,h),('R',joined,r)]:
    for n in [43500,44000,44519,44520,44521,44522,44523,44524]:
     row=dict(**detail,arm=arm,n=n)
     top=(p*n+prefix).max()
     if n>=limit or top>=1:continue
     lim=[];wits=[]
     for g,idx in grp.items():
      val,j=horizon(p[idx],prefix[idx],rate[idx],n,1)
      lim.append(val);j=idx[j]if j is not None else None;wits.append(j)
      populations.append(dict(**row,population=('target','rivals','side','toe')[g],horizon=val,point=name(j)if j is not None else '',prior=p[j]*n if j is not None else None,initial=prefix[j]if j is not None else None,rate=rate[j]if j is not None else None))
     t,other,side,weld=lim
     idx=grp[0];future=rate[idx]
     fresh=1+np.min((1-prefix[idx][future>0])/future[future>0]) if future.max()>0 else np.inf
     cap=min(fresh,other,side,weld);first=min(lim);net=cap/first
     def clearance(goal):
      if not np.isfinite(goal) or cap<goal:return None
      full=n*p[idx];spare=1-prefix[idx]-(goal-1)*future
      if np.min(spare)<0:return None
      j=full>0
      if not j.any():return 0.
      return max(0.,1.-np.min(spare[j]/full[j]))
     acrit=clearance(1.1*first)
     asat=clearance(cap)
     def bound(u):return (u-1)/(1.1*t-1)if np.isfinite(t)and np.isfinite(u)else None
     limits.append(dict(**row,status='eligible',prefix_probes=1,peak_prior=n*p.max(),peak_after_prefix=top,target_keep=t,other_main=other,side=side,weld_horizon=weld,target_clear=fresh,keep_system=first,non_target_cap=cap,gain=net,side_rate_fraction=bound(side),weld_rate_fraction=bound(weld),alpha_goal=acrit,alpha_cap=asat))
     for x in range(4):
      avail=min(other,side if not x&1 else np.inf,weld if not x&2 else np.inf)
      pre=min(avail,t);post=min(avail,fresh)
      gain=post/pre if np.isfinite(pre) else None
      exclusions.append(dict(**row,excluded_code=x,retained=pre,cleared=post,gain=gain))
     if arm=='R' and curve=='W3':
      th=next(float(q['H'])for q in tests if q['rule']=='finite' and q['view']==view and q['curve']==curve and float(q['local'])==.0001 and int(q['n'])==n)
      key0=wits[0];left=1-n*p[key0]
      local=dict(point=name(key0),margin=left,initial_H=h[key0],initial_R=prefix[key0],marginal=prefix[key0]-h[key0],saving=(th-1)*(h[key0]-r[key0]),slack=left-th*h[key0],excess=prefix[key0]+(th-1)*r[key0]-left,other_cap=cap,point_R=t,held=th,retightened=first)
      assert abs(local['marginal']-local['saving']-local['slack']-local['excess'])<1.e-15
      expense.append(dict(**row,**local))
      if n in [44520,44521]:
       for y0 in np.arange(0.,41.,.25):
        trial,j=horizon(p[idx],prefix[idx],rate[idx],n*(1-y0/1.e6),1)
        recovery.append(dict(weld=row['weld'],n=n,clear_ppm=y0,target_horizon=trial,competitor_horizon=min(lim[1:]),gain=min(trial,min(lim[1:]))/first))
   print(tag,curve,view,'max error',max(err),flush=True)
   del ext,p,h,r,a,joined,prefix,rate
 for nm,pack in [('critical_limits',limits),('exclusion_cases',exclusions),('clearance_curve',recovery),('population_limits',populations),('point_balance',expense),('channel_peaks',channels)]:
  table(out/(nm+'.csv'),pack)
 print('Direct surviving horizons',len(err),'maximum relative error',max(err),flush=True)
if __name__=='__main__':solve_groups(*[Path(t)for t in sys.argv[1:5]],sys.argv[5],Path(sys.argv[6]))
