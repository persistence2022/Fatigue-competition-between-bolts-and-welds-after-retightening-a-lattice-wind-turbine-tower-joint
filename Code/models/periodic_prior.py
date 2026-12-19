from pathlib import Path
import numpy as np
import sys,json,itertools
from actions import build_all,stress,cycles,orient,table
from range_enclosure import periodic_series,half_ranges,search,joint_bounds
def diagnostic():
    y=np.array(list(itertools.product(range(4),repeat=8)),dtype=float).T
    rng=np.random.default_rng(173)
    def vector(x):
        a=half_ranges(periodic_series(x))
        return np.sort(a,axis=0)
    v=vector(y)
    for j in range(1,8):assert np.array_equal(vector(np.roll(y,j,axis=0)),v)
    assert np.array_equal(v[0::2],v[1::2])
    for m in (5,8,17,40,173):
        x=rng.normal(0,3,(m,1000));u=rng.normal(0,.1,x.shape)
        a,b=vector(x),vector(x+u)
        assert (np.abs(a-b)<=np.ptp(u,axis=0)+1.e-12).all()
        assert np.array_equal(vector(x[::-1]),a)
    print('Cyclic records',y.shape[1],5000,flush=True)
def calculate(base,dest,cards,out,enclose,which='all'):
    dest.mkdir(parents=True,exist_ok=True);out.mkdir(parents=True,exist_ok=True)
    enclose.mkdir(parents=True,exist_ok=True)
    diagnostic()
    if which=='test':return
    coeff=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    if which in ('rates','all'):
        f=dict(np.load(base/'histories/W225.npz'))
        for pop in ['main','side','DNV']:
            b=f[pop]if pop=='DNV'else f['beam'][:,0:240]if pop=='main'else f['beam'][:,240:]
            code=pop+'_W3'if pop!='DNV'else 'weld_DNV_sector'
            c=coeff['weld'if pop=='DNV'else code]
            y=orient(pop)
            with (dest/('500_W225_'+code+'.bin')).open('wb')as file:
                block=max(1,30000//len(y))
                for i in range(0,b.shape[1],block):
                    width=slice(i,i+block)
                    thickness=f['DNV_thickness'][width]if pop=='DNV'else None
                    x=stress(b[:,width],pop,y,thickness).reshape(len(b),-1)
                    inc=cycles(periodic_series(x),[c])[0]
                    sample=x[:,::71]
                    v=cycles(np.tile(sample,(2,1)),[c])-cycles(sample,[c])
                    assert np.allclose(inc[::71],v[0],rtol=1.e-9,atol=1.e-22)
                    inc.astype('<f8',copy=False).tofile(file)
            print('Cyclic',pop,flush=True)
    if which in ('actions','all'):
        build_all(base,dest,cards,'full',out,('W3',),True)
    if which in ('enclose','all'):
        results=search(base,'full',['04','other','side','sector','normal'],19,closed=True)
        table(enclose/'closed_populations.csv',results);table(enclose/'closed_joint.csv',joint_bounds(results))
if __name__=='__main__':calculate(*[Path(s) for s in sys.argv[1:6]],*sys.argv[6:])
