import sys,json,math,itertools
from pathlib import Path
import numpy as np
from probe_fields import paired,table,rows
from evidence import rain
from paths import firstrecord,amplitude
from paired_intervals import upper_rate
from window_transfer import fibre,charge
from transition import charges
from range_enclosure import bound,coefficients,quantization,increment,half_ranges
def theorem_check():
    z=np.array(list(itertools.product(range(4),repeat=8)),float).T
    assert (np.max(half_ranges(z),axis=0)==np.ptp(z,axis=0)).all()
    rng=np.random.default_rng(117314)
    u=rng.uniform(-15.,15.,size=(47,10000))
    a=np.array([0.,5.,40.,198.,202.])[:,None]
    y=np.r_[np.repeat(a,10000,axis=1),202.+u]
    r=np.sort(half_ranges(y),axis=0)
    assert (r[-1]==np.ptp(y,axis=0)).all() and (r[-2]<=np.ptp(y[4:],axis=0)).all()
    assert (np.count_nonzero(r,axis=0)<=len(y)-4).all()
    print('Largest half cycle',z.shape[1],y.shape[1],flush=True)
def groups(d,th):
    b=d['beam'];w=d['DNV']
    return {'04':(b[:,30:40],'main',1.),'other':(np.concatenate([b[:,:30],b[:,40:]],axis=1),'main',1.),
            'side':(b[:,240:],'side',1.),'normal':(w,'DNV',np.maximum(1.,th/25.)**.2),'sector':(w,'DNV',np.maximum(1.,th/25.)**.2)}
def low_delta(q):
    a,b,d,_=coefficients(q,'main',None)
    return (a-np.hypot(b,d)).min()
def extrema(samples,pop,view,factor):
    res=[]
    for i in range(0,samples.shape[1],120):
        sl=slice(i,i+120)
        w=amplitude(samples[:,sl],pop,view)[0]
        res.append(w*(factor[sl] if not np.isscalar(factor) else factor))
    return np.concatenate(res).max()
def ledgers(source,tag):
    if tag.startswith('D'):
        H,R=[firstrecord(source,tag+c) for c in ('H','R')]
    else:
        p,h,a,r=paired(source,tag)[0]
        H={k:h[k] for k in ('beam','DNV')}
        H['starts']={'locked':0,'window':0}
        R={k:np.concatenate([h[k][:1],a[k],r[k][1:]]) for k in ('beam','DNV')}
        R['starts']={'locked':len(a['beam']),'window':len(a['beam'])}
    return H,R
def screening(source,bounds,dest,*tags):
    dest.mkdir(exist_ok=True,parents=True)
    theorem_check()
    data=dict(np.load(source/'histories/W225.npz'));f=data['beam']
    cs=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())
    law=cs['main_W3'];prior=charge(fibre(f[:,39]),law)
    pc=bound(coefficients(f,'main',None),np.array([39]),np.array([-141.4157]),0.,law,quantization(f,'main'))
    assert np.all(pc[:,0,0]<=prior) and np.all(pc[:,1,0]>=prior)
    refs=rows(bounds/'full_populations.csv')
    def P(g,mode):
        return min(float(r['low']) for r in refs if r['group']==g and r['key']=='prior' and (r['mode']==mode or g in ['normal','sector']))
    proof=[];pairs=[];fibre_trace=[];balance=[];ranges=[];ledger=[]
    for tag in tags:
        H,R=ledgers(source,tag)
        m=R['starts']['locked']-1
        assert m in [4,8]
        x=R['beam'][:,30:40]
        before=low_delta(np.diff(x[:m+1],axis=0))
        after=low_delta(x[m:]-x[:1])
        assert before>1.e-6 and after>1.e-6
        h,r=[fibre(d['beam'][:,39])for d in [H,R]]
        assert h[0]==r[0]
        jump=r[m]-r[0]
        span=np.ptp(r)
        assert span>=jump>law['lower_range_MPa'][0]
        cost0=increment(jump-1.e-8,law)/2.
        costT=increment(span-1.e-8,law)/2.
        C={}
        for arm,y,D in [('H',h,H),('R',r,R)]:
            v=D['starts']['window']
            j=D['starts']['locked']
            for i,u in enumerate(y):
                fibre_trace.append(dict(case=tag,arm=arm,frame=i,stage=('origin' if i==0 else 'adjust' if i<j else 'lock' if i==j else 'entry' if i<v else 'sample'),sigma=u))
            for name,z in [('operation',y[:j+1]),('entry',y[j:v+1]),('window',y[v:]),('locked',y[j:]),('complete',y)]:
                if len(z)==1:u=0.
                else:
                    ts=charges(z,law);u=math.fsum(t['damage']for t in ts)
                    assert math.isclose(max(t['rangeMPa'] for t in ts),np.ptp(z)) and math.isclose(u,rain(z,law),abs_tol=1.e-25,rel_tol=1.e-11)
                    for t in ts:ranges.append(dict(case=tag,arm=arm,scope=name,**t))
                C[arm,name]=u
                ledger.append(dict(case=tag,arm=arm,scope=name,num=len(z),minimum=z.min(),maximum=z.max(),span=np.ptp(z),charge=u,eqBlocks=u/prior))
        op=C['R','operation']
        inter=math.fsum([C['R','complete'],-op,-C['R','locked']])
        tail=C['R','locked']-C['H','locked']
        net=C['R','complete']-C['H','complete']
        assert math.isclose(net,math.fsum([op,inter,tail]),rel_tol=1.e-13)
        high=increment(span,law)/2.
        assert cost0<=costT<=high<=C['R','complete']*(1.+1.e-13)
        balance.append(dict(case=tag,prior=prior,adjustmentMPa=jump,completeMPa=span,extraPeak=span-jump,adjBlocks=op/prior,interactionBlocks=inter/prior,
                      tailBlocks=tail/prior,totalBlocks=net/prior,largestBlocks=high/prior,fracLargest=high/C['R','complete'],
                      lockedH=C['H','locked']/prior,lockedR=C['R','locked']/prior,windowH=C['H','window']/prior,windowR=C['R','window']/prior,
                      feedH=(C['H','locked']-C['H','window'])/prior,feedR=(C['R','locked']-C['R','window'])/prior))
        low={}
        for arm,d in [('H',H),('R',R)]:
            for g,(q,pop,w) in groups(d,data['DNV_thickness']).items():
                c=cs['main_W3' if pop=='main' else 'side_W3' if pop=='side' else 'weld']
                s=extrema(q,pop,g,w)
                t=s
                where=(arm=='R' and g=='04')
                if where:t=extrema(q[m:],pop,g,w)
                count=len(q)-1-m if where else len(q)-1
                cost=.5*(upper_rate(c,s)*int(where)+count*upper_rate(c,t))
                assert cost<1
                for mode in ['fixed','quantized']:
                    floor=P(g,mode)*(1.-cost)-1.e-8
                    low[mode,arm,g]=floor
                    proof.append(dict(case=tag,mode=mode,arm=arm,group=g,rangeMPa=s,tailMPa=t,halfCycles=count+int(where),maxCost=cost,priorLo=P(g,mode),lower=floor))
        for k,mode in enumerate(['fixed','quantized']):
            q=1./pc[k,0,0]
            upR=q*(1.-cost0)+1.e-8
            upRmax=q*(1.-costT)+1.e-8
            for view in ['normal','sector']:
                h0,r0=[min(low[mode,arm,g] for g in ['04','other','side',view])for arm in ['H','R']]
                assert r0<=upRmax<=upR and h0<=q
                held=math.ceil(h0)-1
                lowR=math.ceil(r0)-1
                highR=math.ceil(upR)-1
                n=highR+1
                crit=(2.*(1.-n/q)*10.**law['log10A'][0])**(1./3.)
                assert law['lower_range_MPa'][0]<crit<=jump
                pairs.append(dict(case=tag,mode=mode,view=view,before=before,after=after,priorHi=q,lowerH=h0,lowerR=r0,upperR=upR,upperRwithPeak=upRmax,
                                  lossFloor=h0-upR,lossCeiling=q-r0,holdMinOrdinal=held,holdMaxOrdinal=math.ceil(q)-1,
                                  retightenMinOrdinal=lowR,retightenMaxOrdinal=highR,firstBlocked=n,criticalRangeMPa=crit,dropToBreak=1.-crit/jump))
        print(tag,round(net/prior,6),(r0,upR),(h0,q),flush=True)
    for name,out in [('peak_limits',pairs),('peak_groups',proof),('peak_trace',fibre_trace),('peak_charges',balance),('peak_cycles',ranges),('peak_scopes',ledger)]:
        table(dest/(name+'.csv'),out)
if __name__=='__main__':screening(*[Path(p) for p in sys.argv[1:4]],*sys.argv[4:])
