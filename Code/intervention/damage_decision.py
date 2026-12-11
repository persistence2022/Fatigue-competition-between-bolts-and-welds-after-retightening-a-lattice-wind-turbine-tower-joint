from pathlib import Path
import numpy as np,pandas as pd,json,gzip
o=Path(__file__).resolve().parent;p=o/'kk_pair/sn';d=o.parent/'competition/data';out=[]
meta=pd.read_csv(d/'binary.csv').set_index('channel');cols=['H','R','OP','JOIN','H_TWO']
groups={}
for name, row in meta.iterrows():
    if 'IIW' in name:continue
    old=np.fromfile(d/(name+'.bin'),dtype='<f8').reshape((7,-1))[2]
    z=np.fromfile(p/(name+'_damage_f64.bin'),dtype='<f8').reshape((5,-1))
    assert z.shape[1]==len(old)==row['rows'] and np.all(np.isfinite(z))
    keys=[tuple(json.loads(v)) for v in gzip.open(d/(name+'.keys.gz'),'rt',encoding='utf8')]
    target=np.array([k[0]=='main_04' for k in keys])
    groups[name]=(old,z,keys,target)
diag=[]
for name,(old,z,keys,targ)in groups.items():
    for maskname,mask in [('all',np.ones(len(old),bool)),('04',targ)]:
        if not mask.any():continue
        for i,col in enumerate(cols):
            sub=np.where(mask,z[i],-1); k=np.argmax(sub)
            diag.append(dict(channel=name,subset=maskname,phase=col,points=mask.sum(),max_damage=z[i,k],key=json.dumps(keys[k]),positive=np.sum(z[i,mask]>0)))
pd.DataFrame(diag).to_csv(p/'fixed_summary.csv',index=False,float_format='%.17g',encoding='utf-8-sig')
def run(n,names,arm,clear,acc):
    times=[];tags=[];future=[];oldmax=0.;opmax=0.
    for name in names:
        a,z,keys,tar=groups[name]
        prior=n*a.copy(); original=prior.max()
        if clear:prior[tar]=0.
        rate=z[0 if arm=='H'else 1]


        first=rate if arm=='H'else {'joined':z[3],'split':z[2]+z[1],'omit':z[1]}[acc]
        oldmax=max(oldmax,original);opmax=max(opmax,np.max(prior+first))
        total=prior+first
        possible=rate>0
        vals=np.full(a.size,np.inf);vals[possible]=1+(1-total[possible])/rate[possible]

        if np.any(total>=1): vals[total>=1]=0.
        k=int(np.argmin(vals)); times.append(vals[k]);tags.append((name,keys[k]));future.append(rate.max())
    i=np.argmin(times);time=times[i]
    return dict(time_probes=time if oldmax<1 and opmax<1 else np.nan,
                status='old_exhaustion' if oldmax>=1 else ('first_record_crossing' if opmax>=1 else ('all_rates_zero' if np.isinf(time) else 'conditional')),
                limiting_channel=tags[i][0],limiting_key=json.dumps(tags[i][1]),max_prior_before_reset=oldmax,
                max_after_first=opmax,max_rate=max(future))
for resistance in ['W3','F1','EC3']:
  for w in ['normal','sector']:
    names=['main_'+resistance,'side_'+resistance,'weld_DNV_'+w]
    for n in [0,43000,43500,44000,44500,*range(44523,44533)]:
        for arm,acc in [('H','omit'),('R','joined'),('R','split'),('R','omit')]:
            for clear in [False,True]:
                if arm=='H' and clear:continue
                r=run(n,names,arm,clear,acc);out.append(dict(resistance=resistance,weld=w,old_blocks=n,arm=arm,account=acc,virtual_clear_04=clear,**r))
T=pd.DataFrame(out);base=T.query('virtual_clear_04==False')[['resistance','weld','old_blocks','arm','account','time_probes']].rename(columns={'time_probes':'same_field_retained'})
T=T.merge(base,on=['resistance','weld','old_blocks','arm','account'],validate='many_to_one')
T['gain_only_04']=T.time_probes/T.same_field_retained
T['delta_probes_only_04']=T.time_probes-T.same_field_retained
T.to_csv(p/'same_field_decisions.csv',index=False,float_format='%.17g',encoding='utf-8-sig')
fig=T[(T.arm=='R')&(T.account=='joined')&T.virtual_clear_04].copy()
fig['factor_gain']=fig.gain_only_04
fig['relative_increment_percent']=100*(fig.gain_only_04-1)
fig['retained_status']=fig.merge(T[(T.arm=='R')&(T.account=='joined')&~T.virtual_clear_04][['resistance','weld','old_blocks','status']],on=['resistance','weld','old_blocks'],how='left',suffixes=('','_retained'),validate='one_to_one').status_retained.to_numpy()
fig.to_csv(p/'fig12_gain.csv',index=False,encoding='utf-8-sig',float_format='%.17g')
book=[]
for name,(old,z,keys,tar) in groups.items():
    for n in sorted(set(T.old_blocks)):
        for clear in [False,True]:
            a=n*old.copy()
            if clear:a[tar]=0
            for phase,ex in [('prior',a),('after_op_finite',a+z[2]),('after_first_joined',a+z[3]),('after_first_split',a+z[2]+z[1])]:
                j=int(np.argmax(ex))
                book.append(dict(channel=name,old_blocks=n,clear=clear,phase=phase,peak_utilization=ex[j],count_above_limit=np.sum(ex>=1),key=json.dumps(keys[j])))
pd.DataFrame(book).to_csv(p/'transition_ledger.csv',index=False,encoding='utf-8-sig',float_format='%.17g')
print(T.query('old_blocks in (43500,44000) and arm=="R" and account=="joined" and virtual_clear_04')[['resistance','weld','old_blocks','status','time_probes','same_field_retained','gain_only_04','limiting_key']].to_string(index=False))
