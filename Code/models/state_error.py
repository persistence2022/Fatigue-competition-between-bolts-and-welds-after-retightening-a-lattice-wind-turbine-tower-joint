from pathlib import Path
import sys,math
import numpy as np
from recover import table
from range_enclosure import search,joint_bounds
from response import rows

def offset(fields,labels,view,e):
    prior,h,adj,r=fields
    for y,s in [(h,-1.),(r,1.)]:
        assert y['beam'].shape[0]==9
        if view=='normal':
            force=e*math.pi*12.095**2
            y['beam'][[6,2],240+589,0]+=s*force*np.array([1.,-1.])
        else:
            k=labels.index(['TC1-18',0])
            t=max(prior['DNV_thickness'][k]/25.,1.)**.2
            for j in (0,1):y['DNV'][[2,6],k,j]+=s*(e/t)*np.array([1.,-1.])

def study(source,out):
    out.mkdir(exist_ok=True,parents=True)
    d=[];c=[]
    cases=[('limit','normal',44000,2.e-5,14),('limit','normal',44000,2.1e-5,14),('shift','normal',44000,2.5e-5,15),
           ('limit','sector',44000,1.75e-4,14),('limit','sector',44000,1.90e-4,14),('shift','sector',44000,2.e-4,15),('shift','sector',44000,2.05e-4,15),
           ('limit','both',44521,5.e-3,11),('limit','both',44521,1.e-2,11)]
    for key,view,n,e,depth in cases:
        pool=['04','other','side','normal','sector']
        data=search(source,'full',pool,depth,extra=[0,n],state_error=e if key=='limit'else 0.,
                    fault=(lambda x,y:offset(x,y,view,e))if key=='shift'else None)
        for item in data:
            if item['mode']=='fixed'and item['group']not in ['normal','sector']:continue
            if item['n']!=n:continue
            c.append(dict(test=key,direction=view,limitMPa=e,**item))
        for j in joint_bounds(data):
            if j['n']!=n or j['mode']!='quantized'or view not in ('both',j['view']):continue
            assert j['RHLo'] is not None and j['RHHi'] is not None
            z=dict(test=key,limitMPa=e,depth=depth,gainLoPPM=1.e6*(j['RHLo']-1.),gainHiPPM=1.e6*(j['RHHi']-1.),**j)
            d.append(z)
            print(key,j['view'],n,e,'ratio',j['RHLo'],j['RHHi'],'ppm',z['gainLoPPM'],z['gainHiPPM'],flush=True)
        table(out/'state_error.csv',d)
        table(out/'state_groups.csv',c)
if __name__=='__main__':study(Path(sys.argv[1]),Path(sys.argv[2]))
