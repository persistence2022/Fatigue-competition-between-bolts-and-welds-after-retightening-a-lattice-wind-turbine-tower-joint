from pathlib import Path
import numpy as np
import sys,math,json
from response import index,applied,rows
from paths import section_labels
from recover import table

def limits(delta,part,th):
    if part in ('M04','all_main','side'):
        mask={'M04':slice(30,40),'all_main':slice(0,240),'side':slice(240,None)}[part]
        x,y,z=np.moveaxis(delta[:,mask],-1,0)
        R=12.095 if part=='side'else 21.653
        return (abs(x)+4.*np.hypot(y,z)/R)/(np.pi*R**2)
    x,y,z=np.moveaxis(delta,-1,0)
    return (abs(x*.5+y*.5)+np.hypot(.5*(x-y),z))*np.maximum(1.,th/25.)**.2
def check(source,vertices,dest):
    th=np.load(source/'histories/W225.npz')['DNV_thickness']
    names=section_labels(source,index(source)[2])
    data=[];records=[]
    for t in 'HR':
        a,b=[dict(np.load(source/f'response/{tag}{t}.npz'))for tag in ('D2','D2p')]
        loads=[applied(d,tag+t,rows(vertices))for d,tag in [(a,'D2'),(b,'D2p')]]
        k=np.flatnonzero(abs(b['time']-1.)<1.e-10)
        j=np.flatnonzero(abs(a['time']-1.)<1.e-10)
        assert len(j)==17 and len(k)==51
        assert list(b['step'][k])==['PATH_%02d'%j for j in range(1,52)]
        assert np.allclose(loads[1][k],np.tile(loads[0][j],(3,1)),rtol=0.,atol=1.e-10)
        assert np.allclose(np.diff(loads[1],axis=0)[:,0].clip(-.50000001,.50000001),np.diff(loads[1],axis=0)[:,0],atol=1.e-7)
        assert abs(np.diff(loads[1],axis=0)[:,1]).max()<=1000.0001
        record=dict(arm=t,states=len(b['time']),first=k[16]+1,returnOne=k[33]-k[16],returnTwo=k[-1]-k[33])
        selector=[('start',a,j,b,k[:17]),('one',b,k[:17],b,k[17:34]),('two',b,k[17:34],b,k[34:])]
        for label,l,r in [('closureOne',16,33),('closureTwo',33,50)]:
            selector.append((label,b,k[[l]],b,k[[r]]))
        if k[16]+1==len(a['time']) and np.allclose(loads[1][:k[16]+1],loads[0],atol=1.e-8):
            selector.append(('prefix',a,np.arange(len(a['time'])),b,np.arange(k[16]+1)))
        if record['returnOne']==record['returnTwo']:
            p=np.arange(k[16],k[33]+1);q=np.arange(k[33],k[50]+1)
            if np.allclose(loads[1][p],loads[1][q],atol=1.e-8):
                selector.append(('increments',b,p,b,q))
        for checkname,u,left,v,right in selector:
            for part in ('M04','all_main','side','DNV'):
                key='DNV'if part=='DNV'else'beam'
                comp=limits(v[key][right]-u[key][left],part,th)
                i,g=np.unravel_index(comp.argmax(),comp.shape)
                pop='main'if part in ('M04','all_main')else part
                item=names[pop][g+(30 if part=='M04'else 0)]
                ch=dict(arm=t,comparison=checkname,part=part,samples=len(left),peak=comp[i,g],at=item,position=int(i+1),rms=np.sqrt(np.mean(comp**2)))
                data.append(ch)
        records.append(record)
    dest.mkdir(exist_ok=True,parents=True)
    table(dest/'return_paths.csv',records);table(dest/'return_errors.csv',data)
    print('Matched paths',records,flush=True)
if __name__=='__main__':check(*map(Path,sys.argv[1:4]))
