from pathlib import Path
import numpy as np
import gzip,json,itertools,sys
from response import rows
from recover import table
from shape import jacobians

points=np.array(list(itertools.product([-1.,0.,1.],repeat=3)))
s=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]],float)
weights=np.array([[s[:,k]*np.prod(1+s[:,np.arange(3)!=k]*p[np.arange(3)!=k],axis=1)/8. for k in range(3)] for p in points])
t=np.array([[1.,0.,0.],[-.5,2.,-.5],[0.,0.,1.]])
conversion=np.kron(t,np.kron(t,t))
left=np.array([[1.,0.,0.],[.5,.5,0.],[.25,.5,.25]])
right=left[::-1,::-1]
partition=[np.kron(a,np.kron(b,c)) for a,b,c in itertools.product([left,right],repeat=3)]

def det3(a):
    return np.sum(a[...,0,:]*np.cross(a[...,1,:],a[...,2,:]),axis=-1)

def coefficients(x):
    shifted=x-x[:,:1,:]
    matrices=(weights.reshape(-1,8)@shifted).reshape(len(x),27,3,3)
    z=det3(matrices)
    tol=np.maximum(np.abs(shifted).max(axis=(1,2))**3*1.e-10,1.e-13)
    return z,z@conversion.T,tol

def refine(coef,tol,level=0):
    low=float(min(coef))
    if low>tol:return low,level
    if min(coef.reshape(3,3,3)[::2,::2,::2].flat)<-tol:return None,level
    if level>=7:raise ArithmeticError('Sign unresolved')
    temp=[]
    for split in partition:
        val,k=refine(split@coef,tol,level+1)
        if val is None:return None,k
        temp.append((val,k))
    return min(v for v,k in temp),max(k for v,k in temp)

def element_audit(xyz,ids,cells):
    refined=0;negative=set();n0=0;lev=0;bound=np.inf;minnode=np.inf;measure=np.inf
    mincorner=2.;mincentre=2.
    for i in range(0,len(ids),1024):
        xx=xyz[cells[i:i+1024]]
        det,coef,tol=coefficients(xx)
        raw,scaled=jacobians(xx)
        assert np.allclose(det[:,13],raw[0],rtol=1.e-10,atol=1.e-10)
        minnode=min(minnode,float(det.min()))
        mincorner=min(mincorner,float(scaled[1:].min()))
        mincentre=min(mincentre,float(scaled[0].min()))
        assert (raw[0]>tol).all()
        lowest=coef.min(axis=1)
        pos=lowest>tol
        if pos.any():
            bound=min(bound,float(lowest[pos].min()))
            measure=min(measure,float((lowest[pos]/tol[pos]).min()))
        for j in np.flatnonzero(~pos):
            refined+=1
            a,d=refine(coef[j],tol[j])
            lev=max(lev,d)
            if a is None:negative.add(int(ids[i+j]))
            else:
                bound=min(bound,a)
                measure=min(measure,a/tol[j])
        n0+=int(np.sum((scaled[1:]<=0).any(axis=0)))
    summary=dict(unique=len(cells),centreScaled=mincentre,cornerScaled=mincorner,nonpositiveCorners=n0,gridDetMin=minnode,
                 initialCandidates=refined,maxDepth=lev,negative=len(negative),positiveDetFloor=bound,minToleranceRatio=measure)
    return summary,negative

def analyse(source,decks,dest):
    original=gzip.decompress((source/'intervention/kk_pair/parent225.inp.gz').read_bytes()).decode('ascii').replace('\r','')
    refined=(decks/'coupledH.inp').read_text('ascii')
    geom=json.loads(gzip.decompress((source/'intervention/kk_pair/reader/registry/registered_surface_sampling.json.gz').read_bytes()))
    patch={int(x['node'])for x in rows(source/'intervention/patch_geometry.csv')}
    x=rows(decks/'interior_nodes.csv')
    available={int(r['node'])for r in x}
    summary=[];report=[];exclusions=[]
    def part(text,title):
        sub=text.split('*Part, name='+title+'\n')[1].split('*End Part')[0]
        h,e=sub.split('*Element, type=C3D8R\n')
        ar=np.fromstring(h.split('*Node\n')[1].replace(',',' '),sep=' ').reshape(-1,4)
        cell=np.fromstring(e.split('*')[0].replace(',',' '),sep=' ',dtype=int).reshape(-1,9)
        coords=np.zeros((int(ar[:,0].max())+1,3));coords[ar[:,0].astype(int)]=ar[:,1:]
        return coords,cell[:,0].copy(),cell[:,1:].copy()
    def check(instance,elements,cells,hit):
        dep={int(y) for r in geom['points']if r['instance']==instance and r['fraction_t']in (.5,1.5)and r['status']=='verified_exterior_Q1_face' for y in r['node_labels']}
        active=patch if instance=='TZ0913-2-RAD-2' else set()
        for name,group in [('weld',dep),('contact',active)]:
            if not group:continue
            uses=elements[np.any(np.isin(cells,list(group)),axis=1)]
            report.append(dict(instance=instance,support=name,elements=len(uses),intersect=len(hit.intersection(set(uses)))))
    for block in original.split('*Part, name=')[1:]:
        title=block.split('\n')[0]
        if title.startswith('LS'):continue
        copies=[x.split(',')[0].upper()for x in original.split('*Instance, name=')[1:] if x.startswith(title)]
        coords,ids,cells=part(original,title)
        new,labels,nodes=part(refined,title)
        assert np.array_equal(labels,ids)and np.array_equal(cells,nodes)
        shifts=np.linalg.norm(coords-new,axis=1)
        changed=set(np.flatnonzero(shifts!=0.))
        if title!='TZ0913':assert not changed
        else:assert changed<=available
        info,neg=element_audit(coords,ids,cells)
        affected=set(ids[np.isin(cells,list(changed)).any(axis=1)])
        assert neg.issubset(affected)
        for el in sorted(neg):exclusions.append(dict(part=title,element=el))
        for instance in copies:check(instance,ids,cells,affected)
        step=element_audit(new,ids,cells)[0] if changed else info
        assert step['negative']==0
        for tag,result in [('base',info),('interior',step)]:
            summary.append(dict(part=title,copies=len(copies),layout=tag,relocated=len(changed)if tag=='interior'else 0,
                displacement_mm=shifts.max()if tag=='interior'else 0.,connected=len(affected)if tag=='interior'else 0,**result))
        print(title,len(changed),len(affected),len(neg),step['initialCandidates'],step['maxDepth'],step['positiveDetFloor'],step['minToleranceRatio'],flush=True)
    assert sum(r['copies']*r['unique']for r in summary if r['layout']=='base')==410618
    assert report and sum(r['intersect']for r in report)==0
    dest.mkdir(exist_ok=True,parents=True)
    for name,r in [('solid_map',summary),('negative_cells',exclusions),('unchanged_support',report)]:table(dest/(name+'.csv'),r)
if __name__=='__main__':analyse(*[Path(f)for f in sys.argv[1:4]])
