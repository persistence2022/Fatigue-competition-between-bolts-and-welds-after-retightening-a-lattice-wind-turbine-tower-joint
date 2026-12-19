import sys,itertools,json,math
from pathlib import Path
import numpy as np
from actions import griddata,localdata,targets,mask_for,select,paired,rows,table,stress,cycles
from range_enclosure import increment
def charges(s,c):
    t=[]
    for j,x in enumerate(s):
        if t and x==s[t[-1]]:continue
        while len(t)>1 and (x-s[t[-1]])*(s[t[-1]]-s[t[-2]])>0:t.pop()
        t.append(j)
    stack=[];part=[]
    def add(i,j,h):
        r=abs(s[i]-s[j])
        part.append(dict(start=i,stop=j,rangeMPa=r,weight=h,damage=float(h*increment(r,c))))
    for j in t:
        stack.append(j)
        while len(stack)>2:
            i,m,n=stack[-3:]
            if abs(s[i]-s[m])>abs(s[m]-s[n]):break
            if len(stack)==3:
                add(i,m,.5)
                stack.pop(0)
            else:
                add(i,m,1.)
                del stack[-3:-1]
    for i,j in zip(stack,stack[1:]):add(i,j,.5)
    assert math.isclose(sum(v['damage']for v in part),cycles(s[:,None],[c])[0,0],rel_tol=1.e-11,abs_tol=1.e-23)
    return part
def study(base,rates,cards,events,out,tags):
    out.mkdir(exist_ok=True,parents=True)
    laws=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    trajectory=[];account=[];items=[];window=[]
    ages=[43500,44000,44519,44520,44521,44522,44523,44524]
    for tag in tags:
        V,names=paired(base,tag)
        p,h,a,r=[stress(g['beam'][:,39:40],'main',np.array([-141.4157]))[:,0,0]for g in V]
        for name,s in [('prior',p),('H',h),('step',np.r_[h[0],a]),('locked',r),('R',np.r_[h[0],a,r[1:]])]:
            parts=charges(s,laws['main_W3'])
            for k,v in enumerate(s):trajectory.append(dict(case=tag,branch=name,state=k,stress=v))
            for v in parts:account.append(dict(case=tag,branch=name,**v))
        for view in ('normal','sector'):
            paths=rows(events/(tag+'_actions.csv'))
            paths=[v for v in paths if v['curve']=='W3'and v['view']==view and float(v['local'])==.0001]
            directions=rows(events/(tag+'_directions.csv'))
            s,lookup,m=griddata(base,rates,cards,tag,'W3',view,1,names)
            p=s[0];d=s[4]-s[2];u=s[2]
            cand=set()
            for n in ages:
                base_slack=1.-n*p-u
                assert base_slack.min()>0
                ix=np.flatnonzero(d>0)
                j=ix[(base_slack[ix]/d[ix]).argmin()]
                cand.add(int(j))
                H=float(next(y['H']for y in paths if int(y['n'])==n and y['rule']=='finite'))
                metric=1.-n*p-H*u
                k=ix[(metric[ix]/d[ix]).argmin()]
                cand.add(int(k))
            order=[lookup(i) for i in sorted(cand)]
            extra={}
            def add(label,z,b):
                if view=='normal' and label[0]not in 'MS':return
                extra.setdefault(label,[]).append([z,b])
            for x in directions:
                if x['curve']=='W3'and x['view']==view and x['rule'] in ('without','finite'):add(x['section'],float(x['lo']),float(x['hi']))
            for w in order:
                g,t=w.rsplit('/',1);add(g,float(t)-.08,float(t)+.08)
            info={k:(min(a for a,b in v),max(b for a,b in v))for k,v in sorted(extra.items())}
            raw,labels=localdata(V,names,laws,info,'W3',.0001)
            group=mask_for(m,s.shape[1],[])
            possible=np.flatnonzero(1.-p*max(ages)-np.maximum(s[4],u)<=u/u.max()+1.e-9)
            ids=np.unique(np.r_[possible,sorted(cand)])
            names0=[lookup(i)for i in ids]+labels
            small=np.concatenate([s[:5,ids],raw[:5]],axis=1)
            del p,d,u,s,base_slack,metric,ix,raw
            p,h,u,step,b=small
            delta=b-u
            for n in ages:
                ref={r['rule']:r for r in paths if int(r['n'])==n}
                H=float(ref['finite']['H'])
                slack=1.-p*n-H*u
                assert slack.min()>-1.e-10
                pos=np.flatnonzero(delta>0.)
                to_loss=slack[pos]/delta[pos]
                to_end=(1.-p[pos]*n-u[pos])/delta[pos]
                k=pos[to_loss.argmin()];j=pos[to_end.argmin()]
                theta=to_loss.min();end=to_end.min()
                assert theta<=end+1.e-10
                label=dict(case=tag,view=view,n=n)
                items.append(dict(**label,toLoss=theta,toStop=end,lossPoint=names0[k],endPoint=names0[j],lockedSlack=slack[k],operationCharge=delta[k],
                                  repeatSaving=(H-1)*(h[k]-u[k]),fractionRemaining=1-p[k]*n))
                for factor in np.linspace(0,1,41):
                    left=(1.-p*n-u)-factor*delta
                    ok=left.min()>0.
                    assert ok==(factor<end)
                    row=dict(**label,factor=factor,eligible=int(ok))
                    if ok:
                        with np.errstate(divide='ignore'):
                            span=1+left/u
                        w=span.argmin();frac=span[w]/H
                        assert (frac<1.)==(factor>theta)
                        if factor in (0.,1.):
                            key='finite' if factor==1 else 'without'
                            refval=float(ref[key]['RH'])
                            assert abs(frac/refval-1)<1.e-7,(n,frac,refval)
                        window.append(dict(**row,ratio=frac,point=names0[w]))
                    else:window.append(dict(**row,ratio=None,point=None))
            print(tag,view,[(q['n'],q['toLoss'],q['toStop'])for q in items[-5:]],flush=True)
    for name,series in [('operation_history',trajectory),('opening_ranges',account),('charge_limits',items),('charge_profile',window)]:
        table(out/(name+'.csv'),series)
if __name__=='__main__':study(*[Path(s)for s in sys.argv[1:6]],sys.argv[6:])
