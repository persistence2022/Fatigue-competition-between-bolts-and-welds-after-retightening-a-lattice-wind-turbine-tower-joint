from pathlib import Path
import sys, json
import numpy as np
from paths import firstrecord, section_labels
from response import index, rows
from recover import table
from range_enclosure import bound, coefficients, quantization
ages=np.asarray([0,44000,44521,44522,44523,44524],dtype=int)
branches=['hold','lock','total']
epsilon=2.e-11

def parts(a,key):
    if key=='DNV':return a[key]
    if key=='main':return a['beam'][:,:240]
    return a['beam'][:,240:]

def functions(prior,hold,ret,key):
    th=prior['DNV_thickness'] if key=='DNV' else None
    p=parts(prior,key)
    v=parts(ret,key)
    c=ret['starts']['locked']
    assert c>0
    return [coefficients(q,key,th) for q in [p,parts(hold,key),v[c:],v]],(quantization(p,key) if th is None else None)

def grid(label):
    if label=='normal':return np.arange(1396),0.,np.array([0.])
    if label=='sector':return np.arange(1396),1.25,np.arange(-58.75,60.,2.5)
    sections=dict(side=np.arange(720),other=np.r_[0:30,40:240],M04=np.arange(30,40))
    return sections[label],1.25,np.arange(-178.75,180.,2.5)

def envelopes(origin,law,i,v,h,floor):
    c,error=origin
    levels=[]
    for start in range(0,len(i),2200):
        k=slice(start,start+2200)
        p=bound(c[0],i[k],v[k],h,law,error)[-1]
        p[1]=np.minimum(p[1]*(1.+epsilon),(1.+epsilon)/floor)
        p[0]*=1.-epsilon
        b=np.stack([bound(r,i[k],v[k],h,law,None)[0]for r in c[1:]])
        b[:,0]*=1.-epsilon
        b[:,1]*=1.+epsilon
        assert np.all(p[1]>=p[0]) and np.all(b[:,1]>=b[:,0]) and p[1].max()*ages.max()<1
        levels.append(np.concatenate((p[None],b)))
    return np.concatenate(levels,axis=2)

def evaluate(origin,law,group,floor,keys,maxlevel):
    station,h,angle=grid(group)
    idx=np.repeat(station,len(angle))
    theta=np.tile(angle,len(station))
    best=np.zeros((3,len(ages)))
    high=np.full_like(best,np.inf)
    anchors={}
    count=0
    for level in range(1+(maxlevel if h>0 else 0)):
        data=envelopes(origin,law,idx,theta,h,floor)
        p,b=data[0],data[1:]
        count+=len(idx)
        cover=np.zeros(len(idx),bool)
        details=[]
        for k,n in enumerate(ages):
            z=b/(1.-n*p)
            for j,name in enumerate(branches):
                ll,uu=z[j]
                t=np.argmax(ll)
                if ll[t]>=best[j,k]:
                    anchors[j,k]=dict(point=keys[idx[t]],coordinate=theta[t])
                    best[j,k]=ll[t]
                high[j,k]=min(high[j,k],uu.max())
                assert high[j,k]>=best[j,k]>0
                keep=uu>=best[j,k]*(1.-1.e-13)
                cover|=keep
                choices=sorted(set(keys[q]for q in np.unique(idx[keep])))
                with np.errstate(divide='ignore'):
                    lowRatio=np.min(b[1,0,keep]/b[0,1,keep]) if j==0 else ''
                    upRatio=np.max(b[1,1,keep]/b[0,0,keep]) if j==1 else ''
                details.append(dict(group=group,arm=name,n=n,low=best[j,k],high=high[j,k],**anchors[j,k],
                    choices=' '.join(choices),ratioLow=lowRatio,ratioHigh=upRatio,halfDeg=h))
        if level==maxlevel or h==0.:break
        h*=.5
        theta=(theta[cover,None]+np.array([-h,h])).ravel()
        idx=np.repeat(idx[cover],2)
    return details

def combine(details,view,n):
    values=[r for r in details if r['n']==n and r['group'] in ['M04','other','side',view]]
    result=dict(n=n,view=view)
    possible={}
    for flag in branches:
        target=[r for r in values if r['arm']==flag]
        assert len(target)==4
        lo,hi=[max(r[c]for r in target)for c in ['low','high']]
        can=[r for r in target if r['high']>=lo]
        possible[flag]=can
        result.update({flag+'Lo':lo,flag+'Hi':hi,flag+'Group':' '.join(r['group']for r in can),flag+'Points':' '.join(r['choices']for r in can)})
    direct=[result['lockLo']/result['holdHi'],result['lockHi']/result['holdLo']]
    paired=[min(q['ratioLow'] for q in possible['hold']),max(q['ratioHigh'] for q in possible['lock'])]
    lo=max(direct[0],paired[0])*(1.-epsilon);hi=min(direct[1],paired[1])*(1.+epsilon)
    assert lo<=hi
    result.update(separateLow=direct[0],separateHigh=direct[1],pairedLow=lo,pairedHigh=hi)
    return result
def run(base,enc,out,level,*cases):
    prior=dict(np.load(base/'histories/W225.npz'))
    labels=section_labels(base,index(base)[2])
    laws=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    floors={r['group']:float(r['low'])for r in rows(enc/'full_populations.csv')if r['key']=='prior' and
                    (r['mode']=='quantized'or r['group'] in ['normal','sector'])}
    floors['M04']=floors['04']
    out.mkdir(exist_ok=True,parents=True)
    heads=[];full=[]
    for case in cases:
        hold,ret=[firstrecord(base,case+a)for a in 'HR']
        details=[]
        for label in ['M04','other','normal','sector','side']:
            k='main' if label in ['M04','other']else 'side' if label=='side' else 'DNV'
            law=laws[k+'_W3' if k!='DNV'else 'weld']
            origin=functions(prior,hold,ret,k)
            rows0=evaluate(origin,law,label,floors[label],labels[k],int(level))
            details.extend(rows0)
            print(case,label,flush=True)
        for view in ['normal','sector']:
            for n in ages:
                z=combine(details,view,n)
                heads.append(dict(case=case,**z))
                print(view,n,z['holdGroup'],z['lockGroup'],z['totalGroup'],z['totalLo'],z['totalHi'],(z['pairedLow']-1.)*1.e6,(z['pairedHigh']-1.)*1.e6,flush=True)
        full.extend(dict(case=case,**row)for row in details)
        table(out/'transient_details.csv',full);table(out/'transient_joints.csv',heads)
if __name__=='__main__':run(*[Path(r)for r in sys.argv[1:4]],*sys.argv[4:])
