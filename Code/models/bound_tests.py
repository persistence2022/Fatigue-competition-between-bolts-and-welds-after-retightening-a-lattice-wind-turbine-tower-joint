import json,itertools,functools,sys
import numpy as np
from pathlib import Path
from range_enclosure import half_ranges,enclosure,coefficients,quantization,bound
from recover import cycles,stress
@functools.lru_cache(maxsize=None)
def reductions(a):
 n=len(a)
 if n<=1:return {tuple(a)}
 answers=set()
 for i,x in enumerate(a):
  if (i and a[i-1]<x) or (i+1<n and a[i+1]<x):continue
  if i in (0,n-1):r=a[:i]+a[i+1:];v=(x,)
  else:r=a[:i-1]+(a[i-1]-x+a[i+1],)+a[i+2:];v=(x,x)
  answers.update(tuple(sorted(v+q))for q in reductions(r))
 assert len(answers)==1
 return answers
def half(seq):
 vals=[]
 for s in seq:
  if not vals or s!=vals[-1]:vals.append(s)
 s=[vals[0]]+[y for x,y,z in zip(vals,vals[1:],vals[2:])if (x-y)*(y-z)<0]
 if len(vals)>1:s.append(vals[-1])
 w=tuple(abs(x-y)for x,y in zip(s,s[1:]))
 r=next(iter(reductions(w)))
 return [0]*(len(seq)-1-len(r))+list(r)
def test(base):
 r=np.random.default_rng(280911)
 a=np.asarray(list(itertools.product(range(4),repeat=8)),dtype=float)
 y=half_ranges(a.T);b=np.array([half(row)for row in a]).T
 assert np.array_equal(np.sort(y,axis=0),b)
 e=r.uniform(-1,1,a.shape)
 a1=np.sort(half_ranges((a+e).T),axis=0)
 assert np.all(abs(a1-b)<=np.ptp(e,axis=1)+1.e-12)
 print('Four levels times eight observations',len(a),'segments',reductions.cache_info(),flush=True)
 curves=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
 for pop in ['main','side','DNV']:
  curve=curves['weld'if pop=='DNV' else pop+'_W3']
  for frames in [2,7,16,173]:
   q=r.normal(size=(frames,126,3))
   if pop!='DNV':q=q*[2.e5,2.e5,2.e5]+[5.e5,0,0]
   else:q=q*30.
   q=q.astype('f4').astype(float)
   th=r.uniform(18,45,126)
   m=coefficients(q,pop,th);tick=np.arange(len(th))
   az=r.uniform(-155,155,len(th))
   halfwidth=r.uniform(1e-7,1.5)
   err=quantization(q,pop)
   l=bound(m,tick,az,halfwidth,curve,err)
   for cnt in range(7):
    zz=az+r.uniform(-halfwidth,halfwidth,len(th))
    eps=abs(np.spacing(q.astype('<f4')).astype(float))*.5*(pop!='DNV')
    pp=q+eps*r.uniform(-1.,1.,q.shape)
    a,b,c,k=coefficients(pp,pop,th)
    z=k*np.deg2rad(zz)
    f=a+b*np.sin(z)+c*np.cos(z)
    D=cycles(f,[curve])[0]
    assert np.all((l[1,0]<=D)&(D<=l[1,1]))
 print('Sampled enclosures',126*7*4*3,flush=True)
if __name__=='__main__':test(Path(sys.argv[1]))
