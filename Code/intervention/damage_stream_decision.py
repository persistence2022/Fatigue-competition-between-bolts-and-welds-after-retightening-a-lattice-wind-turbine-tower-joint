from pathlib import Path
import numpy as np,pandas as pd,json,gzip
o=Path(__file__).resolve().parent;p=o/'kk_pair/sn';data=o.parent/'competition/data'
fig=pd.read_csv(p/'fig12_gain.csv');channels={}
for name in pd.read_csv(p/'stream_summary.csv').channel:
    a=np.fromfile(data/(name+'.bin'),dtype='<f8').reshape(7,-1)[2]
    s=np.fromfile(p/(name+'_stream_f64.bin'),dtype='<f8').reshape(7,-1)
    f=np.fromfile(p/(name+'_damage_f64.bin'),dtype='<f8').reshape(5,-1)
    assert np.allclose(s[0],f[3],atol=1.e-25,rtol=1.e-12)
    k=[json.loads(x)for x in gzip.open(data/(name+'.keys.gz'),'rt',encoding='utf8')]
    tar=np.array([z[0]=='main_04'for z in k])
    channels[name]=(a,s,k,tar)
def horizon(names,n,clear):
    t=[];lim=[];prior=0.;first=0.;second=0.
    for name in names:
        a,s,k,tar=channels[name];old=n*a;prior=max(prior,old.max())
        if clear:old[tar]=0.
        first=max(first,(old+s[0]).max());second=max(second,(old+s[1]).max())
        increment=s[2]-s[1];y=np.full(len(old),np.inf);up=increment>0
        y[up]=2+(1-old[up]-s[1,up])/increment[up]
        j=np.argmin(y);t.append(y[j]);lim.append((name,k[j]))
    i=np.argmin(t);status='prior_crossing'if prior>=1 else('first_crossing'if first>=1 else ('second_crossing'if second>=1 else 'conditional'))
    return (t[i] if status=='conditional' else np.nan,status,lim[i][0],json.dumps(lim[i][1]))
out=[]
for r in fig.itertuples():
    names=['main_'+r.resistance,'side_'+r.resistance,'weld_DNV_'+r.weld]
    l,lstat,lchan,lkey=horizon(names,r.old_blocks,False);c,cstat,cchan,ckey=horizon(names,r.old_blocks,True)
    out.append(dict(resistance=r.resistance,weld=r.weld,old_blocks=r.old_blocks,time_keep=l,time_clear=c,
                    keep_status=lstat,clear_status=cstat,keep_limit=lchan,clear_limit=cchan,keep_key=lkey,clear_key=ckey,
                    replay_gain=c/l if np.isfinite(l)and np.isfinite(c)else np.nan,
                    finite_gain=r.factor_gain,finite_time_keep=r.same_field_retained,finite_time_clear=r.time_probes))
f=pd.DataFrame(out);f.to_csv(p/'waveform_replay.csv',index=False,encoding='utf-8-sig',float_format='%.17g')
print(f.query('resistance=="W3" and old_blocks in (43500,44000,44527,44528)')[['weld','old_blocks','time_keep','time_clear','replay_gain','finite_gain']].to_string(index=False))
