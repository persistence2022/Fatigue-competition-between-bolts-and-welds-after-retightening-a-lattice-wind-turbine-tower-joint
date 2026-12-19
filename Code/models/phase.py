from pathlib import Path
import numpy as np
import math,csv,json,itertools,sys,time
from recover import table
def load(field,ch,where,skip=1,units=500):
 assert units in (250,500)
 bins=3600000//units
 a=np.fromfile(where/(str(units)+'_'+field+'_'+ch+'.bin'),'<f8')
 if ch.startswith('main'):return a.reshape(24,10,bins)[:,:,::skip]
 if ch.startswith('side'):return a.reshape(72,10,bins)[:,:,::skip]
 if ch.endswith('_normal'):return a
 return a.reshape(-1,bins//3+1)[:,::skip]
def htimes(p,u,n):
 bolts,b,z=p.shape
 assert b==10 and z%144==0 and p.shape==u.shape and n*p.max()<1.
 width=z//144
 nc=z//width
 f=u.max((1,2))
 spare=np.ascontiguousarray(1-n*p)
 def blocks(v):return v.reshape(-1,width)
 lo=blocks(spare).min(1).reshape(bolts,b*nc)
 jmax=blocks(u).max(1)
 jmin=blocks(u).min(1)
 umax=np.maximum(jmax,np.roll(jmax.reshape(-1,nc),-1,axis=1).ravel()).reshape(bolts,b*nc)
 umin=np.minimum(jmin,np.roll(jmin.reshape(-1,nc),-1,axis=1).ravel()).reshape(bolts,b*nc)
 col=np.arange(nc)
 pairs=(col[:,None]+col[None,:])%nc
 idx=(pairs[:,None,:]+nc*np.arange(b)[None,:,None]).reshape(nc,-1)
 out=np.empty((bolts,nc,width));a=[]
 for j in range(bolts):
  lower=np.maximum(f[j],(umin[j,idx]/lo[j]).max(1))
  out[j]=lower[:,None]
  x,y=np.nonzero(umax[j,idx]/lo[j]>lower[:,None])
  a.append((j*nc+x,j*b*nc+y))
 i=np.concatenate([xy[0]for xy in a]);k=np.concatenate([xy[1]for xy in a])
 dst=out.reshape(-1,width)
 B=np.concatenate([u,u],axis=2).reshape(-1)
 A=blocks(spare)
 for start in range(0,len(i),max(1,1000000//(width*width))):
  l=i[start:start+1000000//(width*width)];r=k[start:start+1000000//(width*width)]
  off=(r//nc)*(2*z)+(r%nc+l%nc)*width
  band=B[off[:,None]+np.arange(2*width-1)]
  mat=np.lib.stride_tricks.sliding_window_view(band,width,axis=1)
  val=(mat/A[r,None,:]).max(2)
  np.maximum.at(dst,l,val)
 with np.errstate(divide='ignore'):
  return 1/np.roll(out.reshape(bolts,z),z//2,axis=1),1/f
