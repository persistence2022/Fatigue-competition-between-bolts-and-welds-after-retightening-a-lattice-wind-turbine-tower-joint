from decimal import Decimal as D,getcontext,ROUND_CEILING
import numpy as np,itertools,bisect,math
getcontext().prec=48
def real(x):return D(float(x))
class Envelope:
 def __init__(self,p,b,u,m,prior,key):
  if not (np.all(p>=0) and np.all((b>=0)&(b<1))and np.all(u>=0)):raise ValueError('negative rates or incompatible initial record')
  rate=p/(1-b)
  j=int(rate.argmax())
  self.endkey=key(j)
  self.end=min(prior,((1-real(b[j]))/real(p[j])) if rate[j]>0 else prior)
  bound=max((u/(1-b)).max(),1.e-100)
  candidates=np.flatnonzero((u>0)&(1-b-p*float(self.end)<=u/bound+1.e-8))
  assert len(candidates)>0
  lines=[]
  for i in candidates:
   v=real(u[i]);lines.append((real(p[i])/v,D(m)+(1-real(b[i]))/v,key(i)))
  lines.sort();h=[]
  for slope,ip,k in lines:
   if h and h[-1][1]==slope:continue
   while h:
    edge=(ip-h[-1][2])/(slope-h[-1][1])
    if edge>h[-1][0]:break
    h.pop()
   if not h:edge=D('-Infinity')
   h.append((edge,slope,ip,k))
  self.segs=[]
  for i,(first,slope,ip,k) in enumerate(h):
   last=min(self.end,h[i+1][0]if i+1<len(h)else self.end)
   if last>max(0,first):self.segs.append((max(D(0),first),last,slope,ip,k))
  self.edges=[v[0]for v in self.segs]
  assert self.edges[0]==0 and self.segs[-1][1]==self.end
 def value(self,x):
  if not 0<=x<=self.end:raise ValueError(x)
  l,r,s,a,k=self.segs[bisect.bisect_right(self.edges,x)-1]
  return a-s*x,k
def joint(x,y):
 i=j=0
 while i<len(x.segs) and j<len(y.segs):
  a,b,s,h,k=x.segs[i];c,d,g,v,z=y.segs[j]
  if min(b,d)>max(a,c):yield max(a,c),min(b,d),s,h,g,v
  if b<=d:i+=1
  if b>=d:j+=1
def intervals(x,y,fac=D(1)):
 blocks=[]
 for l,r,s,a,t,b in joint(x,y):
  delta=a-fac*b;rate=s-fac*t
  if rate==0 and delta<=0:continue
  if rate>0:r=min(r,delta/rate)
  if rate<0:l=max(l,delta/rate)
  if l>=r:continue
  if blocks and blocks[-1][1]==l and x.value(l)[0]>fac*y.value(l)[0]:blocks[-1]=(blocks[-1][0],r)
  else:blocks.append((l,r))
 return blocks
def roots(x,y):
 return sorted(set((a-b)/(s-g) for l,r,s,a,g,b in joint(x,y)if s!=g and l<=(a-b)/(s-g)<=r))
def peak(x,others):
 end=min(r.end for r in [x]+others)
 pts=set([D(0),end]+[t for r in [x]+others for t in r.edges if t<end])
 for a,b in itertools.combinations(others,2):pts.update(t for t in roots(a,b)if t<end)
 return max((x.value(t)[0]/max(h.value(t)[0]for h in others),t)for t in pts)
def span(ranges):return '|'.join(str(i+1)+','+str(int(j.to_integral_value(rounding=ROUND_CEILING))-1)for ll,j in ranges for i in [int(ll)] if i+1<j)
def count(ranges):return sum(max(0,int(j.to_integral_value(rounding=ROUND_CEILING))-1-int(i))for i,j in ranges)
