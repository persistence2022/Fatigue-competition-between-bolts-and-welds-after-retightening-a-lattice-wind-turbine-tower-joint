from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import json, io
import numpy as np
import pandas as pd

import argparse
cli=argparse.ArgumentParser()
cli.add_argument('--results',required=True,type=Path)
cli.add_argument('--out',required=True,type=Path)
args=cli.parse_args()
root=Path(__file__).resolve().parents[2]
out=args.out
out.mkdir(exist_ok=True,parents=True)
def inp(key):
    return (root/'Inputs'/key).read_bytes()
def data(key):
    return pd.read_csv(args.results/(key+'.csv'),low_memory=False,float_precision="round_trip")
def arr(key):
    return np.load(io.BytesIO(inp(key+'.npz')),allow_pickle=False)
def save(name,rows):
    t=pd.DataFrame(rows)
    t.to_csv(out/(name+'.csv'),index=False,encoding='utf-8-sig')
    return t
laws=json.loads(inp('intervention/kk_pair/sn/curves.json'))
def damage(dx,law='main_W3'):
    f=laws[law]
    a,b=f['log10A']
    return np.where(dx>=f['lower_range_MPa'][0],dx**3/10**a,dx**5/10**b)
def rain(v,law):
    y=np.asarray(v,dtype=float)
    y=y[np.r_[True,np.diff(y)!=0]]
    if len(y)<2:return 0.
    y=y[np.r_[True,np.diff(y)[:-1]*np.diff(y)[1:]<0,True]]
    stack=[]; spans=[]; weights=[]
    for s in y:
        stack.append(s)
        while len(stack)>=3:
            last=abs(stack[-1]-stack[-2])
            prev=abs(stack[-2]-stack[-3])
            if last<prev:break
            spans.append(prev)
            if len(stack)==3:
                weights.append(.5)
                stack.pop(0)
            else:
                weights.append(1.)
                del stack[-3:-1]
    spans.extend(abs(np.diff(stack)))
    weights.extend([.5]*(len(stack)-1))
    return np.dot(weights,damage(np.array(spans),law))
def stress(fields,k,theta):
    r=21.653 if k<240 else 12.095
    a=np.deg2rad(theta)
    return np.asarray(fields[:,k,:],dtype=float)@np.array([1/(np.pi*r*r),4*np.sin(a)/(np.pi*r**3),-4*np.cos(a)/(np.pi*r**3)])
prior=arr('histories/W225')['beam']
hold=arr('response/hold')['beam'][15:]
adj=arr('response/retighten')['beam']
points=[(39,-141.4157,'main_W3'),(240+589,57.0961,'side_W3'),(240+589,57.0963,'side_W3')]
n0=44521
checked=[]
for k,az,law in points:
    x,h,r=[stress(u,k,az) for u in (prior,hold,adj)]
    p=rain(x,law)
    costH=rain(h,law)
    costR=rain(np.r_[h[0],r],law)
    rateR=rain(r[4:],law)
    for n in [44000,n0,44522]:
        def life(d,b,u):
            return 1+(1-d-b)/u if d+b<1 else np.nan
        cleared=0 if k==39 else n*p
        checked.append(dict(index0=k,azimuth=az,n=n,p=p,priorLife=1/p,first=x[0],last=x[-1],
            minStress=min(x),maxStress=max(x),bH=costH,bR=costR,uH=costH,uR=rateR,
            H=life(n*p,costH,costH),R=life(n*p,costR,rateR),
            V=life(cleared,costH,costH),C=life(cleared,costR,rateR)))
t=save('points',checked)
q=t[t.n==n0].reset_index(drop=True)
H,R,C=q.H[1],q.R[0],q.C[2]

assert R < H
assert C >= H

rr=[]
for view in ('normal','sector'):
    base=data('actions/full_actions').query("curve=='W3' and rule=='finite' and local==0.0001 and n==44521")
    hh=base.loc[base['view']==view,'H'].item()
    total=(hh-1)*q.uR[0]
    for a in [0,.25,.5,.75,1]:
        b=q.uR[0]+a*(q.bR[0]-q.uR[0])
        remaining=1-n0*q.p[0]-b
        rr.append(dict(view=view,chargeFraction=a,reserve=remaining,rateLimit=remaining/total,
                    reductionRequired=max(0.,1-remaining/total)))
save('rate_limits',rr)
u=data('actions/full_boundaries').query("curve=='W3' and rule=='finite' and local==0.0001").copy()
assert len(u)==2
u['width']=u.RHbelow_right-u.RHbelow_left
for a in ['left','right']:
    u['commonScale_'+a+'_ppm']=(u['RHbelow_'+a]/n0-1)*1e6
    u['reserve_'+a+'_ppm']=(1-u['RHbelow_'+a]/u.prior_end)*1e6
save('window',u[['view','prior_end','RHbelow_left','RHbelow_right','width','commonScale_left_ppm','commonScale_right_ppm','reserve_left_ppm','reserve_right_ppm']])

def compare(g,v,nlo,nhi):
    sub=g[g.group.isin(['M04','other','side',v])]
    result={}
    for k,arm in zip('HRVC','HRHR'):
        part=sub[sub.arm==arm]
        for tag,nn in [('lo',nhi),('hi',nlo)]:
            wanted=np.where((part.group=='M04') & (k in 'VC'),0,nn)
            sub4=part[np.abs(part.n-wanted)<1e-7]
            assert len(sub4)==sub4.group.nunique()==4
            result[k+tag]=sub4[tag].min()
            result[k+tag+'Site']=sub4.loc[sub4[tag].idxmin(),'position']
    for a,b in ['RH','CH','CR','VH','CV']:
        result[a+b+'lo']=result[a+'lo']/result[b+'hi']
        result[a+b+'hi']=result[a+'hi']/result[b+'lo']
    result['C_over_best_other_hi']=result['Chi']/max(result[x+'lo'] for x in 'HRV')
    return result
ans=[]
tab=data('engineering/continuation_groups_large')
orig=data('engineering/continuation_large')
for (case,count),g in tab[(tab.initial==1)&(tab.errorMPa==.01)&tab.case.isin(['D'+str(i) for i in range(1,8)])].groupby(['case','count']):
    for v in ['normal','sector']:
        row=compare(g,v,n0,n0)
        ref=orig[(orig.case==case)&(orig['count']==count)&(orig.n==n0)&(orig['view']==v)].iloc[0]
        for c in ['Hlo','Hhi','Rlo','Rhi','Clo','Chi']:assert np.isclose(row[c],ref[c],rtol=1e-10)
        ans.append(dict(case=case,count=count,view=v,mesh='reference',scale='absolute',errorMPa=.01,nLo=n0,nHi=n0,
                        pairedRHlo=ref.RHlo,pairedRHhi=ref.RHhi,**row))
r=save('four_actions',ans)
assert len(r)==28

ma=data('engineering/matched_horizons')
mp=data('engineering/matched_points')
more=[]
for k in ma[(ma.n==n0)&(ma.errorMPa==.01)].itertuples():
    g=mp[(mp.errorMPa==.01)&(mp['count']==k.count)]
    row=compare(g,k.view,k.nLo,k.nHi)
    for c in ['Hlo','Hhi','Rlo','Rhi','Clo','Chi']: assert np.isclose(row[c],getattr(k,c),rtol=1e-8)
    more.append(dict(case=k.case,count=k.count,view=k.view,scale=k.scale,nLo=k.nLo,nHi=k.nHi,errorMPa=k.errorMPa,**row))
save('matched_D2',more)

reports=data('readings/continuous_reports')
reports=reports[reports.input=='stored'].copy()
assert len(reports)==20736
readings=[]
def report_summary(g,label):
    can=g.conservative<=24
    by_site=[int(((g.guaranteedMask.to_numpy(dtype=np.int64)&(1<<(k-1)))!=0).sum()) for k in range(1,25)]
    readings.append(dict(label=label,N=len(g),certified=int(can.sum()),zero=int((g.conservative==0).sum()),
            one=int((g.conservative==1).sum()),multi=int((can&(g.conservative>1)).sum()),
            site03=by_site[2],site04=by_site[3],bestFixed=max(by_site),
            byInitial=int(((g.guaranteedMask.to_numpy(dtype=np.int64)&np.where(g.old=='W225',8,4))!=0).sum()),
            anySingle=int((g.guaranteedMask>0).sum()),atLeast995=int((can&(g.x>=.995)).sum()),
            atMost95=int((can&(g.x<=.95)).sum())))
report_summary(reports,'all')
report_summary(reports[reports.old!=reports.future],'changed')
report_summary(reports[reports.old==reports.future],'repeated')
for (a,b),g in reports.groupby(['old','future']):report_summary(g,a+' to '+b)
save('reports',readings)
f=data('angles/continuum')

save('angle_counts',f.groupby(['kind','radius','classification',f.old!=f.future],dropna=False).size().rename('cases').rename_axis(['kind','radius','classification','fieldChange']).reset_index())
errors=data('challenge/projection_errors')
spec=data('engineering/spectrum_groups')
spec=spec[spec.n==44524].merge(errors[['group','model','sevenMPa','combinedMPa']],on=['group','model'],validate='m:1')
for c in ['sevenMPa','combinedMPa']:spec[c+'_scale']=spec.allowedMPa/spec[c]
s=spec.groupby(['model','dlc','member'])[['sevenMPa_scale','combinedMPa_scale']].min().reset_index()
save('certificates',s)
bins=pd.read_csv(io.BytesIO(inp('loading/inputs/spectrum_My.csv'))).query('count>0')
lower=(-bins.source_mean_kNm-bins.source_range_kNm/2).to_numpy()/(200*168.3)
upper=(-bins.source_mean_kNm+bins.source_range_kNm/2).to_numpy()/(200*168.3)

c=arr('response/coupledPrior')
time=c['time']
q=np.select([c['step']=='ML001_P05',c['step']=='ML002_M05',c['step']=='ML003_P05'],
            [5*time,5-10*time,-5+10*time],default=np.nan)
idx=np.array([0,24,33])
assert np.all(c['step'][idx]=='ML001_P05')
xx=q[idx]; yy=stress(c['beam'],39,-141.4157)[idx]
assert np.all(np.diff(xx)>0)
dev=float(abs(yy[1]-np.interp(xx[1],xx[[0,2]],yy[[0,2]])))
save('affine_limit',[dict(q0=xx[0],q1=xx[1],q2=xx[2],s0=yy[0],s1=yy[1],s2=yy[2],
                          deviationMPa=dev,minMaxErrorLowerMPa=dev/2)])
result=[]
for name,sl in [('descending',slice(131,44,-1)),('ascending',slice(131,None))]:
    x=q[sl]
    assert min(x)==-5 and max(x)==5 and (np.diff(x)>0).all()
    for k,a,law in [(39,-141.4157,'main_W3'),(829,57.097,'side_W3')]:
        v=stress(c['beam'],k,a)[sl]
        dx=abs(np.interp(upper,x,v)-np.interp(lower,x,v))
        result.append(dict(branch=name,beamIndex0=k,angle=a,fullSpan=abs(v[-1]-v[0]),
                           maxCellRange=max(dx),weightedMiner=bins['count']@damage(dx,law)))
save('spectrum_proxy',result)

raw=b''.join(inp('loading/inputs/section_records.zip.part'+str(i)) for i in range(1,5))
records=ZipFile(io.BytesIO(raw))
ids=pd.read_csv(io.BytesIO(inp('loading/inputs/record_index.csv')))
pair=[(39,-141.4157,'main_W3'),(829,57.097,'side_W3')]
def loads(b):
    return np.column_stack([-b[:,2]/(1e3*200*168.5),b[:,3]/1e6])
def record(r):
    b=np.load(io.BytesIO(records.read(r.member)),allow_pickle=False)
    assert len(b)==r.samples and sha256(b.tobytes()).hexdigest()==r.numeric_sha256
    return loads(b)
samples=data('engineering/window_samples')
dlcs=['dlc1.2','dlc2.4a','dlc2.4b','dlc2.4c','dlc3.1','dlc4.1','dlc6.4']
knots={}
for i,dlc in enumerate(dlcs,1):
    g=samples[(samples.dlc==dlc)&(samples.use17==1)]
    a=ids[ids.member==g.member.iloc[0]].iloc[0]
    x=record(a)[g.frame.to_numpy()-1]
    assert np.allclose(x[:,0],g.q) and np.allclose(x[:,1],g.Mz_kNm/1000)
    y=arr('response/D'+str(i)+'H')
    section=y['beam'][y['time']==1]
    assert section.shape[0]==len(x)==17
    values=np.column_stack([stress(section,k,az)-stress(hold[:1],k,az)[0] for k,az,_ in pair])
    knots[dlc]=(x,values)
fit=[];proxy=[]
for dlc in dlcs:
    train=[knots[x] for x in dlcs if x!=dlc]
    beta=np.linalg.lstsq(np.vstack([x for x,y in train]),np.vstack([y for x,y in train]),rcond=None)[0]
    x,y=knots[dlc]
    residual=np.abs(x@beta-y)
    fit.append(dict(dlc=dlc,q04=beta[0,0],Mz04=beta[1,0],q59=beta[0,1],Mz59=beta[1,1],
                    maxErr04=max(residual[:,0]),maxErr59=max(residual[:,1])))
    for r0 in ids[ids.dlc==dlc].itertuples():
        x=record(r0)
        signal=x@beta
        one=[rain(signal[:,i],law) for i,(_,_,law) in enumerate(pair)]
        proxy.append(dict(dlc=dlc,member=r0.member,samples=r0.samples,occurrence=r0.occurrence,
                         qMin=min(x[:,0]),qMax=max(x[:,0]),one04=one[0],one59=one[1],
                         weighted04=r0.occurrence*one[0],weighted59=r0.occurrence*one[1]))
save('fit',fit)
model=save('records_proxy',proxy)
assert len(model)==342 and sum(model.samples)==2976342

cap=samples[samples.use17==1].q.max()
watch=[]
for a in ids.itertuples():
    o=np.load(io.BytesIO(records.read(a.member)),allow_pickle=False)
    x=loads(o)
    j=np.argmax(x[:,0])
    if x[j,0]>cap:
        watch.append(dict(member=a.member,dlc=a.dlc,key=a.key,peakTime=o[j,0],q=x[j,0],Mz_MNm=x[j,1],
                          sevenWindowUpper=cap,nOutside=int(sum(x[:,0]>cap))))
f=save('validation_targets',pd.DataFrame(watch).sort_values('q',ascending=False))

