from pathlib import Path
import io, hashlib, zipfile
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
inp=out/'inputs'
def read(p):return pd.read_csv(p,encoding='utf-8-sig',float_precision='round_trip')
def save(rows,name):pd.DataFrame(rows).to_csv(out/name,index=False,encoding='utf-8-sig')
my=read(inp/'spectrum_My.csv');my=my[my['count']>0].copy()
lev=168.3
my['q_min']=-(my.source_mean_kNm+my.source_range_kNm/2)/(lev*200)
my['q_max']=-(my.source_mean_kNm-my.source_range_kNm/2)/(lev*200)
lo=float(my.q_min.min());hi=float(my.q_max.max())
my['hits_pos5']=my.q_max>=5;my['hits_neg5']=my.q_min<=-5
assert len(my)==1516 and not my[['hits_pos5','hits_neg5']].any().any()
save(my,'my_positive_bins.csv')
maps=read(inp/'bolt_targets.csv')
sections=read(inp/'assembly_sections.csv')
merged=maps.merge(sections,on=['layout','instance','element','ip'],how='left',validate='1:1')
assert len(merged)==288 and merged.SF1_N.notna().all()
merged['group']=merged.bolt_id.str.split('_').str[0]
merged['offset_N']=merged.SF1_N-merged.command_N
merged['layout']=pd.Categorical(merged.layout,['U','W45','W225'],ordered=True)
keep=['layout','bolt_id','group','angle_deg','instance','element','ip','step','frame','source_line','command_N','SF1_N','offset_N','model_area_mm2','reference_N']
F=merged.sort_values(['layout','bolt_id'])[keep]
save(F,'preload_source_288.csv')
F['layout']=F.layout.astype(str)
states=[]
for tag in ['W45','W225']:
 d=F[F.layout==tag].set_index('bolt_id');e=F[F.layout=='U'].set_index('bolt_id')
 g=d[['group','angle_deg','command_N','SF1_N']].copy()
 g['weak_sector_deg']=int(tag[1:]);g['U_command_N']=e.command_N;g['U_SF1_N']=e.SF1_N
 g['delta_command_N']=e.command_N-d.command_N;g['delta_SF1_N']=e.SF1_N-d.SF1_N;g['difference_from_command_change_N']=g.delta_SF1_N-g.delta_command_N
 g['subgroup']=np.where(g.group=='side','side',np.where(g.command_N<g.U_command_N,'weak','high'))
 states.append(g.reset_index())
D=pd.concat(states,ignore_index=True);save(D,'preload_difference_192.csv')
G=D.groupby(['weak_sector_deg','subgroup']).agg(n=('bolt_id','size'),command_change_N=('delta_command_N','mean'),force_min_N=('delta_SF1_N','min'),force_max_N=('delta_SF1_N','max'),force_mean_N=('delta_SF1_N','mean'),force_absmax_N=('delta_SF1_N',lambda z:np.max(abs(z))),residual_absmax_N=('difference_from_command_change_N',lambda z:np.max(abs(z))),increasing=('delta_SF1_N',lambda z:(z>0).sum()),decreasing=('delta_SF1_N',lambda z:(z<0).sum()),unchanged=('delta_SF1_N',lambda z:(z==0).sum())).reset_index()
save(G,'preload_summary.csv');print(G.to_string(index=False),flush=True)

records=read(inp/'record_index.csv')
assert len(records)==342 and records.samples.sum()==2976342
base=[];cross=[];maxerr=0;cuts=[];tags=['raw168p5','lever168p3','centered168p5']
with zipfile.ZipFile(inp/'section_records.zip') as archive:
 for row in records.itertuples():
  X=np.load(io.BytesIO(archive.read(row.member)),allow_pickle=False)
  assert X.shape==(row.samples,7) and np.isfinite(X).all() and (np.diff(X[:,0])>0).all()
  assert hashlib.sha256(X.astype('<f8',copy=False).tobytes()).hexdigest()==row.numeric_sha256
  v=row.occurrence
  t=X[:,0];y=X[:,2]/1000;M=X[:,3]/1000;i=int(abs(y).argmax());j=int(abs(M).argmax())
  cc=X[:,1:]-X[:,1:].mean(axis=0)
  rr=np.sum(cc[:,1,None]*cc,axis=0)/np.sqrt(np.sum(cc[:,1]**2)*np.sum(cc**2,axis=0))
  rr2=np.corrcoef(X[:,1:].T)[1];assert np.array_equal(np.isnan(rr),np.isnan(rr2))
  maxerr=max(maxerr,float(np.nanmax(abs(rr-rr2))))
  beta=dict(dlc=row.dlc,key=row.key,occurrence=v,n=len(t),duration_s=t[-1]-t[0])
  signal=dict(**beta,My_min_kNm=y.min(),My_max_kNm=y.max(),My_mean_kNm=y.mean(),abs_My_peak_kNm=abs(y[i]),Mz_at_abs_My_peak_kNm=M[i],abs_Mz_peak_kNm=abs(M[j]),time_My_peak_s=t[i],time_Mz_peak_s=t[j],lag_abs_s=abs(t[i]-t[j]),concurrent_peak_ratio=abs(M[i]/M[j]) if M[j] else np.nan,same_peak_instant=int(i==j))
  for ix,key in enumerate(['Mx','My','Mz','Fx','Fy','Fz']):
   if key!='My':signal['rho_My_'+key]=rr[ix]
  cross.append(signal)
  for tag,mom,arm in [(tags[0],y,168.5),(tags[1],y,168.3),(tags[2],y-y.mean(),168.5)]:
   qv=-mom/(arm*200)
   record=dict(**beta,variant=tag,q_min=qv.min(),q_max=qv.max(),q_mean=qv.mean(),My_at_qmin_kNm=mom[qv.argmin()],My_at_qmax_kNm=mom[qv.argmax()])
   for k,mask in {'pos5':qv>=5,'neg5':qv<=-5,'above_spectrum':qv>hi,'below_spectrum':qv<lo}.items():
    record[k+'_n']=int(mask.sum());record[k+'_time_s']=float(np.sum((mask[:-1].astype(float)+mask[1:].astype(float))*np.diff(t)*.5))
   base.append(record)
assert maxerr<=1e-10
df=pd.DataFrame(base);xy=pd.DataFrame(cross);save(df,'support_by_trajectory.csv');save(xy,'concurrent_by_trajectory.csv')
for variant,subset in df.groupby('variant',sort=False):
 for key,block in [('all',subset),*subset.groupby('dlc')]:
  wp=block.occurrence*block.duration_s
  entry=dict(variant=variant,dlc=key,records=len(block),n=block.n.sum(),q_min=block.q_min.min(),q_max=block.q_max.max(),qmin_key=block.loc[block.q_min.idxmin(),'key'],qmax_key=block.loc[block.q_max.idxmax(),'key'])
  for tag in ('pos5','neg5','above_spectrum','below_spectrum'):
   entry[tag+'_records']=int((block[tag+'_n']>0).sum());entry[tag+'_n']=int(block[tag+'_n'].sum())
   entry[tag+'_time_fraction']=float((block[tag+'_time_s']*block.occurrence).sum()/wp.sum())
  cuts.append(entry)
save(cuts,'support_summary.csv')
crows=[]
for key,block in [('all',xy),*xy.groupby('dlc')]:
 for var in ['rho_My_Mx','rho_My_Mz','rho_My_Fx','rho_My_Fy','rho_My_Fz','concurrent_peak_ratio','lag_abs_s']:
  x=block[var].dropna();perc=x.quantile([0,.1,.25,.5,.75,.9,1]).to_list()
  crows.append(dict(dlc=key,metric=var,records=len(block),valid=len(x),q0=perc[0],q10=perc[1],q25=perc[2],q50=perc[3],q75=perc[4],q90=perc[5],q100=perc[6],abs_median=x.abs().median()))
save(crows,'concurrent_summary.csv')
print('Reconstructed 342 trajectories, 1516 spectrum cells and 288 retained preload forces.')
