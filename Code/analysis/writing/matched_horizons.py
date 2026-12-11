import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np

def read_columns(path, ncols):
    raw = np.fromfile(path, dtype='<f8')
    return raw.reshape((-1, ncols), order='F')

def time_limit(prior, debit, rate):
    if np.any(prior >= 1):
        return 'prior_crossing', None
    if np.any(prior + debit >= 1):
        return 'prefix_crossing', None
    positive = rate > 0
    if not np.any(positive):
        return 'survives', np.inf
    return 'survives', 1 + np.min((1 - prior[positive] - debit[positive]) / rate[positive])

def ratio(a, b):
    return a/b if a is not None and b is not None and np.isfinite(a) and np.isfinite(b) and b > 0 else None

def main(pkg, dest):
    raw_dir = pkg/'competition/data'
    model = pkg/'intervention/kk_pair/sn'
    states = list(csv.DictReader((pkg/'analysis/mechanism/critical_limits.csv').open(encoding='utf-8-sig')))
    original = {(r['bolt'], r['weld'], int(r['n']), r['arm']):r for r in states}
    rows = []
    ages = sorted({int(r['n']) for r in states})
    max_error = 0
    for bolt in ['W3','F1','EC3']:
        for toe in ['DNV_normal','DNV_sector']:
            channels = ['main_'+bolt,'side_'+bolt,'weld_'+toe]
            arrays = []
            for ch in channels:
                old = read_columns(raw_dir/(ch+'.bin'),7)[:,2]
                new = read_columns(model/(ch+'_damage_f64.bin'),5)
                with gzip.open(raw_dir/(ch+'.keys.gz'),'rt',encoding='utf8') as fp:
                    mask = np.fromiter((json.loads(l)[0]=='main_04' for l in fp),dtype=bool)
                assert len(mask)==len(old)==len(new)
                arrays.append((old,new,mask))
            assert [int(g[2].sum()) for g in arrays] == [1440,0,0]
            for age in ages:
                limits = {}
                status = {}
                for arm in ['H','R']:
                    for clear in [False, True]:
                        group = []
                        pool_status = []
                        for old,new,mask in arrays:
                            d = age * old
                            if np.any(d >= 1):
                                group.append(None)
                                pool_status.append('prior_crossing')
                                continue
                            if clear:

                                d[mask]=0
                            prefix,rate = (new[:,0],new[:,0]) if arm=='H' else (new[:,3],new[:,1])
                            st,lim = time_limit(d,prefix,rate)
                            group.append(lim)
                            pool_status.append(st)
                        state = 'prior_crossing' if 'prior_crossing' in pool_status else ('prefix_crossing' if 'prefix_crossing' in pool_status else 'survives')
                        limits[arm,clear] = min(group) if state == 'survives' else None
                        status[arm,clear] = state
                    r = original[bolt,toe,age,arm]
                    assert (r['status']=='eligible') == (status[arm,False]=='survives')
                    if r['status']=='eligible':
                        assert limits[arm,False] is not None
                        diffs=[abs(limits[arm,False]/float(r['keep_system'])-1),
                               abs(ratio(limits[arm,True],limits[arm,False])/float(r['gain'])-1)]
                        max_error = max(max_error,*diffs)
                h,r,c = limits['H',False],limits['R',False],limits['R',True]
                adjust = ratio(r,h)
                clear = ratio(c,r)
                both = ratio(c,h)
                if adjust is not None and clear is not None:
                    assert np.isclose(adjust*clear,both,rtol=2e-14,atol=0)
                rows.append(dict(resistance=bolt,weld=toe,prior_blocks=age,exposure_selection='specified' if age in [43500,44000] else 'exploratory',
                                 held_status=status['H',False],adjusted_status=status['R',False],adjusted_clear_status=status['R',True],
                                 held=h,adjusted=r,adjusted_clear=c,adjusted_over_held=adjust,clear_over_adjusted=clear,
                                 adjusted_clear_over_held=both))
    assert len(rows)==42 and max_error<1e-12
    dest.mkdir(parents=True,exist_ok=True)
    with (dest/'Table_S1.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(json.dumps({'conditions':len(rows),'specified':sum(r['exposure_selection']=='specified' for r in rows),
                      'largest_relative_discrepancy':max_error},indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description='Compare no adjustment, adjustment and conditional history clearance at matched loads.')
    parser.add_argument('package',type=Path)
    parser.add_argument('output',type=Path)
    a=parser.parse_args()
    main(a.package.resolve(),a.output.resolve())
