from certify import *
def verify_tables(angles,dense,reference,end=''):
    a=rows(angles/('continuum'+end+'.csv'))
    pk=rows(angles/('material_maxima'+end+'.csv'))
    assert len(a)==20224 and len(pk)==5089
    def key(r):
        k=(*[r[s]for s in ('old','future','bolt','weld','view','kind')],int(float(r['radius'])))
        return (*k,round(float(r['value'] if 'value'in r else r['x']if r['kind']=='grid'else r['n']),10))
    assert len(set(key(r) for r in a))==len(a)
    def rates(row):
        return np.array([float(row[s])for s in ('loLower','hiLower','loUpper','hiUpper')])
    for plain in (dense,reference):
        arr=rows(plain)
        obs={key(r):r for r in arr}
        assert len(arr)==len(obs)==len(a)
        for r in a:
            m=obs[key(r)]
            v=rates(r)
            assert 1.<=v[0]<=v[1] and v[0]<=v[2]<=v[3] and v[1]<=v[3]
            low,up=float(m['lower']),float(m['upper'])
            assert not (v[3]<1.1 and v[0]>1.1)
            category=-1 if v[3]<1.10 else 1 if v[0]>1.10 else 0 if v[1]<1.10<v[2] else 2
            assert category==int(r['classification'])==int(m['status']),(key(r),category,m)
            assert v[0]<=low<=v[1] and v[2]<=up<=v[3]
    print('Continuous angle comparisons',len(a),flush=True)
def enumerate_blocks():
    rng=np.random.default_rng(293575)
    combinations=0
    for width in [1,2,3,5,10]:
        k=144*width
        a=rng.random((4,10,k))
        b=rng.random(a.shape)
        b[b<.25]=0.
        b[0]=0.
        b[1,0,3:11]=1.
        a[2,1,450%k]=1.
        azimuths=np.arange(k)-k//2
        for n in (0.,.75,.999):
            result=inverse(a,b,n)
            keep=np.array([np.max(np.roll(b,-m,axis=-1)/(1.-n*a),axis=(1,2))for m in azimuths]).T
            assert np.allclose(result,keep,rtol=5.e-13,atol=1.e-15)
            combinations+=result.size
    print('Checks against explicit permutations',combinations,flush=True)
def enumerate_caps():
    rng=np.random.default_rng(3122)
    for unused in range(80):
        fresh=rng.uniform(.01,.52,size=4)
        g=fresh[:,None]+rng.uniform(0.,.83,size=(4,3))
        external=float(rng.uniform(0.,1.))
        aligned=np.array(list(itertools.product(*g)))
        direct=[]
        for j in range(4):
            at=aligned.copy()
            at[:,j]=fresh[j]
            direct.append(np.maximum(external,aligned.max(1))/np.maximum(external,at.max(1)))
        box=np.array([[g.min(1),g.min(1),g.max(1),g.max(1)]])
        cap=max(external,fresh.max())
        lo,hi,alpha,beta=ratio_interval(box,[cap,cap])[0]
        assert lo<=np.min(direct,1).max()<=hi+1.e-14
        assert alpha<=np.max(direct,1).max()<=beta+1.e-14
    print('Independent extrema',80*81*4,flush=True)

def identifiers(r):
    return tuple(r[k] for k in ('old','future','bolt','weld','view','kind'))+(float(r['value'] if 'value' in r else r['x']if r['kind']=='grid'else r['n']),float(r['radius']))
def both(first,second):
    assert len(first)==len(second)==20224
    for r,q in zip(first,second):
        assert identifiers(r)==identifiers(q)and r['classification']==q['classification']
        for suffix in ('Lower','Upper'):
            assert max(float(e['lo'+suffix])for e in (q,r))<=min(float(e['hi'+suffix])for e in (q,r))
def deliver(work,dest):
    from shutil import copyfile
    dest.mkdir(exist_ok=True,parents=True)
    for src,end in [('coverAll',''),('coverB','_offset')]:
        for col in ('continuum','material_maxima'):
            copyfile(work/src/(col+'.csv'),dest/(col+end+'.csv'))
    coarse={identifiers(r):r for r in rows(work/'combined50/results/decision.csv')}
    fine={identifiers(r):r for r in rows(work/'direct025/screen_direct.csv')}
    direct={identifiers(r):r for r in rows(dest/'continuum.csv')}
    tests=[('L0','H0','DNV','normal',.995,45,'Lower'),('L1','H1','IIW','normal',.995,45,'Lower'),('W225','U','DNV','sector',.98,0,'Lower'),('W225','U','DNV','sector',.98,5,'Lower'),('W225','U','DNV','sector',.98,5,'Upper')]
    plots=[]
    for a,b,w,v,x,r,c in tests:
        key=(a,b,'W3',w,v,'grid',x,r)
        record=direct[key]
        plots.append(dict(old=a,future=b,bolt='W3',weld=w,view=v,fraction=x,radius=r,extremum=c,coarse=float(coarse[key][c.lower()]),fine=float(fine[key][c.lower()]),lo=float(record['lo'+c]),hi=float(record['hi'+c])))
    table(dest/'continuum_points.csv',plots)
def validate(angles,dense,reference):
    for s in ('','_offset'):
        verify_tables(angles,dense,reference,s)
    both(rows(angles/'continuum.csv'),rows(angles/'continuum_offset.csv'))
    enumerate_blocks()
    enumerate_caps()
def compute(inp,work):
    for folder,peakDepth,steps in [('coverAll',12,[.625,.125,.025]),('coverB',14,[.5,.1,.02])]:
        path=work/folder
        generate(inp,path,peakDepth)
        solve(inp,path,13,steps)
        verify_tables(path,work/'direct025/screen_direct.csv',work/'direct/screen_direct.csv')
    both(rows(work/'coverAll/continuum.csv'),rows(work/'coverB/continuum.csv'))
if __name__=='__main__':compute(Path(sys.argv[1]),Path(sys.argv[2]))
