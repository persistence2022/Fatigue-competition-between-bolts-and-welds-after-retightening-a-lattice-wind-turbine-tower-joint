from pathlib import Path
import numpy as np
import pandas as pd
import sys

keys=['old','future','x','target','radius']
identity=keys+['centre']
def read(x):
    return pd.read_csv(x,float_precision='round_trip',keep_default_na=False)
def verify(readings,dense):
    table=read(readings/'continuous_reports.csv')
    q=read(dense/'sensor_direct.csv')
    loc=read(dense/'reading_locations.csv')
    s=read(readings/'continuous_sites.csv')
    a=read(readings/'continuous_counts.csv')
    bounds=read(readings/'continuous_targets.csv')
    assert len(bounds)==96 and len(a)==288 and len(s)==13824 and len(table)==41472 and len(q)==20736
    assert len(loc)==144 and set(table.input)=={'stored','rounded'}
    assert np.all(table.targetMaxLo<=table.targetMaxHi)
    assert all(np.all(bounds[c+'Lo']<=bounds[c+'Hi'])for c in ['n','cap','fresh','unknown'])
    assert np.all(table.target==np.where(table.old=='W225',4,3))
    ref=np.where(q.minSensors<0,25,q.minSensors)
    baseline=q.assign(exact=ref)
    for name in ['stored','rounded']:
        r=table.loc[table.input==name].merge(baseline,on=identity,validate='one_to_one')
        assert len(r)==20736
        for rule in ['rule','fixed','any','all','unknown']:
            lim=a.loc[a.input==name]
            assert (lim[rule+'Guaranteed']<=lim[rule+'Possible']).all()
        guaranteed=r.guaranteedMask.to_numpy()
        possible=r.possibleMask.to_numpy()
        assert np.all((guaranteed&possible)==guaranteed)
        masks=r.oneSiteMask.to_numpy()
        assert np.all((guaranteed&masks)==guaranteed)
        assert np.all((possible&masks)==masks)
        assert np.all(r.optimistic<=r.conservative)
        assert np.all(r.optimistic<=r.exact) and np.all(r.exact<=r.conservative)
        assert np.array_equal(r.optimistic<=1,possible>0)
        assert np.array_equal(r.conservative<=1,guaranteed>0)
        assert np.array_equal(r.conservative==0,r.none>1.10+1.e-12)
        assert np.array_equal(r.optimistic==0,r.conservative==0)
        assert np.all(possible<1<<24)
        t=r.target.to_numpy()-1
        assert np.all(((guaranteed>>t)&1)<=(r.targetOnly>1.10+1.e-12))
        assert np.all(((possible>>t)&1)>=(r.targetOnly>1.10+1.e-12))
        for branch,mask,stat in [('Guaranteed',guaranteed,'conservative'),('Possible',possible,'optimistic')]:
            v=(mask[:,None]>>np.arange(24))&1
            key=['bolt%02d'%i for i in range(1,25)]
            totals=r.assign(**{key[j]:v[:,j]for j in range(24)}).groupby(keys,sort=True)[key].sum()
            match=loc.set_index(keys).reindex(totals.index)[key]
            assert (totals<=match).all().all() if branch=='Guaranteed' else (totals>=match).all().all()
            sites=s[(s.input==name)&(s['mode']==branch)].pivot(index=keys,columns='site',values='success')
            assert np.array_equal(sites.reindex(totals.index).to_numpy(),totals.to_numpy())
            c=r.assign(rule=(mask>>t)&1,fixed=v[:,2],any=mask>0,all=r[stat]<=24,unknown=r[stat]==0,
                       stable=r.optimistic==r.conservative).groupby(keys,sort=True)
            comp=a.loc[a.input==name].set_index(keys).reindex(totals.index)
            for test in ('rule','fixed','any','all','unknown','stable'):
                assert np.array_equal(c[test].sum(),comp[test+('' if test=='stable'else branch)])
        print(name,len(r),sum(r.optimistic==r.conservative),sum(possible==guaranteed),flush=True)
    p=table.loc[table.input=='stored'].set_index(identity).sort_index()
    u=table.loc[table.input=='rounded'].set_index(identity).sort_index()
    assert np.all(u.optimistic<=p.optimistic)and np.all(u.conservative>=p.conservative)
    assert np.all((p.guaranteedMask&u.guaranteedMask)==u.guaranteedMask)
    assert np.all((p.possibleMask&u.possibleMask)==p.possibleMask)
    v=read(readings/'reading_limits.csv')
    for centre in (-150.,150.):
        r=v.loc[v.centre==centre]
        assert r.loc[r['mode']=='seven','ratioLo'].min()>1.10
        assert r.loc[r['mode']=='omission','ratioHi'].max()<=1.10
        assert r.loc[r['mode']=='all_witness','ratioHi'].max()<1.10
        z=table.loc[(table.old=='L1')&(table.future=='L1')&(table.centre==centre)&(table.x==.9)&(table.radius==0)]
        assert len(z)==2 and (z.optimistic<=7).all() and (z.conservative>=7).all()
if __name__=='__main__':verify(*[Path(q)for q in sys.argv[1:3]])
