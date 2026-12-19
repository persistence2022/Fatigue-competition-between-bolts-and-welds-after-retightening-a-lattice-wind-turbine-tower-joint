from pathlib import Path
import sys,json,math
import numpy as np
from paths import section_labels
from mixture import block_paths,primary,extra,rotate
from transient import grid,parts
from response import index,rows
from recover import table
from range_enclosure import bound,coefficients,quantization
from evidence import project,rain

ages=(0,44000,44520,44521)
margin=3.e-11
def sequences(base,name):
    if name.startswith('D2p'):
        from probe_fields import paired
        _,h,a,_=paired(base,'full')[0]
        seq=[{}, {}, {}, {}]
        number=int(name[-1])
        assert number in (1,2,3)
        for j,letter in enumerate('HR'):
            raw=np.load(base/'response'/('D2p'+letter+'.npz'))
            edges=[np.flatnonzero(raw['step']=='PATH_%02d'%q)[-1]for q in (17,34,51)]
            assert all(abs(raw['time'][k]-1.)<1.e-10 for k in edges)
            for lab in ('beam','DNV'):
                c=raw[lab]
                pref=[h[lab][:1]]+([a[lab]]if j else [])
                seq[j][lab]=np.concatenate(pref+[c[:edges[2 if number==3 else 0]+1]])
                q=min(2,number)
                seq[2+j][lab]=c[edges[q-1]:edges[q]+1]
        return seq
    blocks={(t,k):p for t,k,p in block_paths(base,name)}
    return [blocks[q]for q in [('H','ramp'),('R','total'),('H','window'),('R','window')]]
def rates(samples,pad,law,i,a,h,error):
    out=[]
    for w in range(0,len(i),1800):
        m=slice(w,w+1800)
        p=bound(samples[0],i[m],a[m],h,law,pad)[-1]
        d=[bound(z,i[m],a[m],h,law,None,state_error=error)[0]for z in samples[1:]]
        c=[bound(z,i[m],a[m],h,law,None,closed=True,state_error=error)[0]for z in samples[-2:]]
        out.append(np.stack([p]+d+c))
    y=np.concatenate(out,axis=2)
    y[:,0]*=1.-margin;y[:,1]*=1.+margin
    assert (y[:,0]<=y[:,1]).all()
    return y
def examine(base,prior,seq,group,law,labels,floor,depth,m,error,ages=ages,rounding=True):
    pop='main'if group in ('M04','other')else 'side' if group=='side'else 'DNV'
    th=prior['DNV_thickness'] if pop=='DNV'else None
    pad=quantization(parts(prior,pop),pop)if pop!='DNV' and rounding else None
    samples=[coefficients(parts(m,pop),pop,th)for m in [prior]+seq]
    idx,h,z=grid(group)
    I=np.repeat(idx,len(z));a=np.tile(z,len(idx))
    tasks=list((count,n,t) for count in ('window','cyclic')for n in ages for t in range(2))
    peak=np.zeros(len(tasks));upper=np.full(len(tasks),np.inf)
    loc={}
    for level in range((depth if h else 0)+1):
        y=rates(samples,pad,law,I,a,h,error)
        p=y[0]
        p[1]=np.minimum(p[1],(1.+margin)/floor)
        assert np.all(p[1]>=p[0])and p[1].max()*max(ages)<1.
        need=np.zeros(len(I),bool);reports=[]
        for k,(count,n,t)in enumerate(tasks):
            u=y[(3 if count=='window'else 5)+t]
            b=y[1+t]
            d=1.-n*p-b
            assert d[0].min()>0.
            haz0=u[0]/d[0]
            haz1=np.divide(u[1],d[1],out=np.full_like(d[1],np.inf),where=d[1]>0.)
            j=haz0.argmax()
            if haz0[j]>=peak[k]:
                peak[k]=haz0[j];loc[k]=(int(I[j]),a[j])
            upper[k]=min(upper[k],haz1.max())
            assert upper[k]>=peak[k]>0.
            live=haz1>=peak[k]*(1.-margin)
            need|=live
            if level<depth and h:continue
            assert d[1].min()>0. and np.isfinite(upper[k])
            sites=' '.join(labels[s]for s in np.unique(I[live]))
            limits=[]
            for v in p[:,live]:
                last=1.-v*n
                times=[]
                for j0 in (0,1):
                    x=y[1+j0,(1-j0 if t==0 else j0),live]
                    z=y[(3 if count=='window'else 5)+j0,(1-j0 if t==0 else j0),live]
                    with np.errstate(divide='ignore'):
                        times.append(m+(last-x)/z)
                assert all(np.all(l>m)for l in times)
                limits.append(times[1]/times[0])
            item=max(np.max(l)for l in limits) if t==0 else min(np.min(l)for l in limits)
            assert item>0. and np.isfinite(item)
            s,ang=loc[k]
            life=lambda v:m+1./v
            reports.append(dict(group=group,arm='HR'[t],count=count,n=n,lo=life(upper[k])*(1.-margin),hi=life(peak[k])*(1.+margin),candidates=sites,position=labels[s],index=s,angle=ang,halfWidth=h,paired=item*(1.+margin if t==0 else 1.-margin)))
        if level==depth or not h:break
        h*=.5
        a=(a[need,None]+np.array([-h,h])).ravel()
        I=np.repeat(I[need],2)
    for r in reports:
        k=r['index']
        def stress(m):return project(m,pop,k,0,r['angle'],None if th is None else th[k])
        j='HR'.index(r['arm'])
        p=rain(stress(prior),law)
        x=rain(stress(seq[j]),law)
        y=stress(seq[j+2])
        u=rain(y if r['count']=='window'else rotate(y),law)
        val=m+(1.-p*r['n']-x)/u
        assert r['lo']*(1.-margin)<=val<=r['hi']*(1.+margin)
        r.update(samplePrior=p,sampleInitial=x,sampleRepeat=u,sampleHorizon=val)
    return reports
def summarize(records,n,count,view):
    y=[r for r in records if r['group']in [view,'main','other','side','M04']and r['count']==count]
    values={};holders={}
    for k in 'HRC':
        use=[q for q in y if q['arm']==('R'if k=='C'else k)and q['n']==(0 if k=='C' and q['group']=='M04' else n)]
        assert len(use)==4
        lo,hi=[min(q[index]for q in use)for index in ('lo','hi')]
        assert lo>1. and hi>=lo
        possible=[q for q in use if q['lo']<=hi]
        holders[k]=possible
        values[k+'lo']=lo;values[k+'hi']=hi
        values[k+'Groups']=' '.join(q['group']for q in possible)
        values[k+'Points']=' '.join(q['candidates']for q in possible)
    values['indLo']=values['Rlo']/values['Hhi']
    values['indHi']=values['Rhi']/values['Hlo']
    values['pairLo']=min(r['paired']for r in holders['R'])
    values['pairHi']=max(r['paired']for r in holders['H'])
    values['RHlo']=max(values['indLo'],values['pairLo'])
    values['RHhi']=min(values['indHi'],values['pairHi'])
    for i,j in (('C','H'),('C','R')):
        values[i+j+'lo']=values[i+'lo']/values[j+'hi']
        values[i+j+'hi']=values[i+'hi']/values[j+'lo']
    if 'M04'not in values['RGroups'] or not n:
        values['CHlo']=values['RHlo'];values['CHhi']=values['RHhi']
        values['CRlo']=values['CRhi']=1.
    else:values['CRlo']=max(1.,values['CRlo'])
    assert all(values[q+'lo']<=values[q+'hi']for q in ('RH','CH','CR'))
    values['sign']=int(values['RHlo']>1.)-int(values['RHhi']<1.)
    return values
def run(base,enc,out,depth=17,cases=primary,error=0.,suffix=''):
    out.mkdir(exist_ok=True,parents=True)
    prior=dict(np.load(base/'histories/W225.npz'))
    laws=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    keys=section_labels(base,index(base)[2])
    floors={r['group']:float(r['low'])for r in rows(enc/'full_populations.csv')if r['key']=='prior'and (r['mode']=='quantized'or r['group']in ['normal','sector'])}
    floors['M04']=floors['04']
    report=[];detail=[]
    for tag in cases:
        seq=sequences(base,tag)
        entries=[];m=3 if tag=='D2p3'else 1
        for group in ('M04','other','side','normal','sector'):
            key='main'if group in ('M04','other')else 'side' if group=='side'else 'DNV'
            law=laws[key+'_W3'if key!='DNV'else'weld']
            entries.extend(examine(base,prior,seq,group,law,keys[key],floors[group],int(depth),m,error))
            print(tag,group,len(entries),flush=True)
        detail.extend(dict(case=tag,initial=m,errorMPa=error,**r)for r in entries)
        for view in ('normal','sector'):
            for count in ('window','cyclic'):
                for n in ages:
                    record=summarize(entries,n,count,view)
                    report.append(dict(case=tag,initial=m,errorMPa=error,count=count,n=n,view=view,**record))
                    print(tag,count,n,view,record['RHlo'],record['RHhi'],record['HGroups'],record['RGroups'],flush=True)
        table(out/('continuation_groups'+suffix+'.csv'),detail)
        table(out/('continuation'+suffix+'.csv'),report)
if __name__=='__main__':run(*map(Path,sys.argv[1:4]),int(sys.argv[4]),sys.argv[5:]or primary)
