from pathlib import Path
import numpy as np
import sys,json
from response import applied,rows
from recover import table
from paths import firstrecord,analyse
from paired_intervals import audit
from whole_records import amplitude,cost
from spectrum import envelope,cost as spectral

def readings(inp,vertices,tag):
    v=firstrecord(inp,tag+'H')
    st=np.load(inp/('response/'+tag+'H.npz'))
    q=applied(st,tag+'H',vertices)
    q[:,1]*=.001
    x=np.vstack([np.zeros(2),q])
    s=np.concatenate([v['beam'],v['DNV']],axis=1)
    knots=v['vertex']
    assert len(x)==len(s) and len(knots)==17
    positions=np.array([[float(t['q']),.001*float(t['Mz_kNm'])] for t in vertices if t['case']==tag])
    assert np.allclose(x[knots],positions,rtol=1.e-13,atol=1.e-13)
    return x,(s-s[0]).reshape(len(s),-1),knots

def discrepancy(inp,site,prior,out,tag):
    v=rows(site/'all_vertices.csv')
    ref=rows(prior/'record_error.csv')
    labels=sorted(set(r['case'] for r in ref))
    d=next(i['dlc']for i in v if i['case']==tag)
    omitted=next(i['case']for i in ref if i['dlc']==d)
    assert len(labels)==7
    x,y,ix=readings(inp,v,tag)
    train=[readings(inp,v,k)for k in labels if k!=omitted]
    X=np.vstack([u[idx]for u,z,idx in train])
    Y=np.vstack([z[idx]for u,z,idx in train])
    assert X.shape==(102,2)
    thick=np.load(inp/'histories/W225.npz')['DNV_thickness']
    results=[];steps=[]
    for model,ncols in [('bending',1),('paired',2)]:
        u=X[:,:ncols]
        beta=np.linalg.solve(u.T@u,u.T@Y)
        fit=(x[:,:ncols]@beta)
        diff=(fit-y).reshape(len(y),-1,3)
        for name,sec in [('04',slice(30,40)),('other',np.r_[0:30,40:240]),('side',slice(240,960)),('normal',slice(960,None)),('sector',slice(960,None))]:
            delta=amplitude(diff[:,sec,:],name,thick)
            errors=delta.max(axis=1)
            arc=float(errors.max())+1.e-9
            m=[z for z in ref if z['model']==model and z['group']==name]
            assert len(m)==7
            aux,=[z for z in m if z['case']==omitted]
            held=float(aux['testErrorMPa'])
            inner=float(aux['innerMPa'])
            pool=max(float(z['testErrorMPa'])for z in m)
            a=dict(model=model,group=name,dlc=d)
            results.append(dict(**a,testMPa=arc,testKnotMPa=errors[ix].max(),representativeMPa=held,representativeRatio=arc/held,innerMPa=inner,innerRatio=arc/inner,sevenMPa=pool,combinedMPa=max(arc,pool)))
            for j in range(len(x)):
                steps.append(dict(**a,state=j,q=x[j,0],torque_MNm=x[j,1],atKnot=int(j in ix),worstMPa=errors[j]))
    table(out/'projection_errors.csv',results)
    table(out/'projection_history.csv',steps)
    return results

def apply_limits(inp,m,prior,out):
    from math import comb
    rules=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())
    maxerr={(v['model'],v['group']):float(v['combinedMPa'])for v in m}
    inputs=rows(prior/'record_capacities.csv')
    numbers=rows(prior/'spectrum_groups.csv')
    powers=rows(prior/'spectrum_powers.csv')
    key=lambda r:(r['member'],r['model'],r['group'])
    terms={}
    for u in powers:
        terms.setdefault(key(u),[]).append([comb(5,i)*float(u['m'+str(i)]) for i in range(6)])
    a=[]
    for u in inputs:
        h=terms[key(u)]
        a.append(h if len(h)==2 else h+h)
    pol=np.array(a)
    vec=lambda c:np.array([float(u[c])for u in inputs])
    error=np.array([maxerr[u['model'],u['group']]for u in inputs])
    cf=lambda g:rules['main_W3' if g in ('04','other') else 'side_W3'if g=='side' else 'weld']
    k=np.array([envelope(cf(v['group']))for v in inputs])
    assert len(inputs)==len(numbers)==3*5*342*2
    tv=np.zeros((2,len(inputs)))
    ratios=[]
    for ix,factor in enumerate([1.,2.]):
        for g in ['04','other','side','normal','sector']:
            mask=np.array([u['group']==g for u in inputs])
            tv[ix,mask]=cost(vec('steps')[mask],vec('rangeBound')[mask],vec('variationBound')[mask],factor*error[mask],cf(g))
        sp=spectral(pol,k,error*factor)
        ratios.append(np.minimum(sp,tv[ix])/vec('reserve'))
    minfactor=np.array([float(u['allowedMPa'])for u in numbers])/error
    assert ((minfactor>1)==(ratios[0]<1.)).all()and ((minfactor>2)==(ratios[1]<1.)).all()
    index={(key(r),r['n']):j for j,r in enumerate(inputs)}
    assert all((key(u),u['n'])==(key(v),v['n'])for u,v in zip(numbers,inputs))
    output=[]
    for t in rows(prior/'spectrum_limits.csv'):
        groups=['04','other','side',t['view']]
        chosen=[index[((t['member'],t['model'],g),t['n'])]for g in groups]
        w=chosen[np.argmin(minfactor[chosen])]
        output.append(dict(case=t['case'],member=t['member'],dlc=t['dlc'],model=t['model'],view=t['view'],n=int(t['n']),binding=inputs[w]['group'],factor=minfactor[w],ratio=max(ratios[0][chosen]),twiceRatio=max(ratios[1][chosen])))
    assert len(output)==342*2*3*2
    table(out/'uniform_limits.csv',output)
    print('Uniform scale',len(output),flush=True)

def run(inp,rates,site,bounds,prior,out):
    tag='D4x'
    analyse(inp,rates,site/'all_vertices.csv',out,[tag])
    audit(inp,bounds,out,[tag])
    m=discrepancy(inp,site,prior,out,tag)
    apply_limits(inp,m,prior,out)

if __name__=='__main__':run(*[Path(k)for k in sys.argv[1:]])
