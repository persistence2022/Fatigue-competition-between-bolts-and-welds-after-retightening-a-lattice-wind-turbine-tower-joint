import argparse
from pathlib import Path
from math import fsum
import numpy as np
from timing import INPUT, LAWS, rows, export, sequences
from record_bounds import half_cycles
from orthogonal_bending import limits, TAGS


def zero_prior(source):
    cases = {r['case']:r['dlc'] for r in rows(source/'record_error.csv')
             if r['model']=='paired' and r['group']=='04'}
    def series(name):
        values = rows(source/(name+'.csv'))
        return {(v['case'],v['view'],v['count']):v for v in values
                if v['case'] in cases and v['n']=='0' and v['initial']=='1'}
    base = series('continuation')
    wide = series('continuation_large')
    assert len(base)==28 and base.keys()==wide.keys()
    data = []
    for key in sorted(base):
        nominal,row = base[key],wide[key]
        lo,hi = float(row['RHlo']),float(row['RHhi'])
        assert float(nominal['errorMPa'])==0. and float(row['errorMPa'])==.01
        assert lo<=float(nominal['RHlo'])<=float(nominal['RHhi'])<=hi
        data.append(dict(case=key[0],dlc=cases[key[0]],view=key[1],count=key[2],
                         H=nominal['HPoints'],R=nominal['RPoints'],nominalLo=nominal['RHlo'],
                         nominalHi=nominal['RHhi'],errorMPa=row['errorMPa'],RHlo=lo,RHhi=hi,
                         order='loss' if hi<1. else 'gain' if lo>1. else 'unresolved'))
    return data


def thread_strength(out):
    data = []
    for r in rows(out/'probe_balance.csv'):
        if not float(r['limitingMultiplier'])>0.:
            continue
        held = float(r['heldLife'])
        reserve = float(r['reserveBefore'])-float(r['firstDamage'])
        scale = float(r['limitingMultiplier'])
        rate = float(r['excess'])/float(r['lossProbes'])
        assert abs(scale*(held-1.)*rate-reserve)<1.e-12
        for k in (1.,1.05,1.1,1.15,1.18,1.19,1.2,scale**(-.2)):
            point = 1.+reserve*k**5/rate
            data.append(dict(n=r['n'],view=r['view'],section=r['section'],angleDeg=r['angleDeg'],
                             fraction=r['chargeFraction'],initial=r['firstDamage'],rate=rate,
                             rateLimit=scale,strengthLimit=scale**(-.2),strength=k,rateFactor=k**(-5),
                             pointToHeld=point/held))
    return data


def record_groups(data):
    labels = np.array([v['dlc'] for v in data])
    groups = {g:np.flatnonzero(labels==g) for g in sorted(set(labels))}
    weight = np.array([float(v['weight']) for v in data])
    lower = np.array([float(v['toeLo']) for v in data])
    assert len(labels)==342 and len(groups)==7
    assert np.all(weight>0.) and np.all(lower>=0.) and lower.max()>0.
    return groups,weight,lower


def upper(data):
    return np.array([[float(v[tag+'Upper']) for v in data] for tag in TAGS])


def ratio_bound(u, lower, weight, groups, permute, delta):
    assert 0.<=delta<1.
    ordered = [(i,np.sort(weight[i])) for i in groups.values()]
    def score(ratio):
        values = u-ratio*lower
        values += delta*np.abs(values)
        if permute:
            return fsum(vals@np.sort(values[i]) for i,vals in ordered)
        return weight@values
    a,b = 0.,1.
    while score(b)>0.:
        b *= 2.
    for _ in range(56):
        mid = .5*(a+b)
        if score(mid)>0.:
            a = mid
        else:
            b = mid
    return b+1.e-12


def outcomes(u, base, post, groups, weights, lower, delta):
    for flag in (False,True):
        hi = [ratio_bound(x,lower,weights,groups,flag,delta) for x in u]
        yield dict(allocation='permuted' if flag else 'archived',M04=hi[0],other=hi[1],
                   prior=max(hi),complete=base+max(max(hi),post))

def allocation_checks(out):
    first,later = limits(out)
    data = rows(out/'record_caps.csv')
    bounds = rows(out/'bending_bounds.csv')
    def scenario(name):
        return [v for v in data if v['scenario']==name and v['divisions']=='32']
    original = scenario('extended')
    groups,weights,lower = record_groups(original)
    def check(series):
        assert all(x['member']==y['member'] and x['dlc']==y['dlc'] and x['weight']==y['weight']
                   for x,y in zip(original,series,strict=True))
    shift = []
    for name in ('trainingPositive','bothSides'):
        changed = scenario(name)
        check(changed)
        assert [v['toeLo'] for v in changed]==[v['toeLo'] for v in original]
        for case,ids in groups.items():
            for local in (False,True):
                a,b = (changed,original) if local else (original,changed)
                u = upper(b)
                u[:,ids] = upper(a)[:,ids]
                for result in outcomes(u,first,later,groups,weights,lower,0.):
                    shift.append(dict(dlc=case,inside=a[0]['scenario'],outside=b[0]['scenario'],**result))
    export(out/'case_allowances.csv',shift)
    values = []
    for scale in sorted(set(float(t['scale']) for t in bounds)):
        cells = max(int(t['cells']) for t in bounds if float(t['scale'])==scale)
        chosen = [t for t in bounds if float(t['scale'])==scale and int(t['cells'])==cells]
        check(chosen)
        groups,weights,lower = record_groups(chosen)
        for delta in (0.,.1,.25,.5):
            for result in outcomes(upper(chosen),first,later,groups,weights,lower,delta):
                values.append(dict(scale=scale,cells=cells,weightRadius=delta,**result))
    export(out/'occurrence_intervals.csv',values)



def gauge_transfer(source):
    data = []
    E = 206000.
    r = 21.653
    for c in rows(source/'extremes'/'three_gauges.csv'):
        if c['case']!='full':
            continue
        margin = float(c['minimum'])-float(c['required'])
        for radius in (r,24.):
            a,b = (radius/r)**2,(radius/r)**3
            gain = max(a,(a+4*b)/3.)
            eps = 1.e6*margin/(E*gain)
            if radius==r:
                assert abs(eps-float(c['incrementBoundMicrostrain']))<1.e-8
            data.append(dict(section=c['section'],n=c['n'],EmodMPa=E,effectiveRadiusMM=r,
                             gaugeRadiusMM=radius,areaRatio=a,modulusRatio=b,errorGain=gain,
                             marginMPa=margin,incrementMicrostrain=eps,readingMicrostrain=eps/2.))
    assert len(data)==2
    return data


def damage(signal, key):
    law = LAWS[key]
    r = half_cycles(signal)
    above = r>=law['lower_range_MPa'][0]
    values = np.where(above,r**3/10.**law['log10A'][0],r**5/10.**law['log10A'][1])
    return .5*fsum(values)


def prior_pairs(out):
    row, = [r for r in rows(out/'probe_balance.csv') if r['view']=='normal' and float(r['chargeFraction'])==1.]
    a = np.deg2rad(float(row['angleDeg']))
    r = 21.653
    with np.load(INPUT/'histories'/'W225.npz') as z:
        f,m,n = z['beam'][:,int(row['section'])-1].astype(float).T
    x = (f+4.*(m*np.sin(a)-n*np.cos(a))/r)/(np.pi*r*r)
    p = damage(x,'main_W3')
    joined = damage(np.r_[x,x],'main_W3')
    extra = joined-2*p
    b = float(row['firstDamage'])
    j = int(row['n'])
    assert abs(p-float(row['priorRate']))<1.e-15 and extra>0.
    threshold = int(np.ceil((1.-j*p-b)/extra))
    data = []
    for k in sorted(set([0,1,10,25,50,threshold-1,threshold,100,200,j//2])):
        assert 0<=2*k<=j
        before = 1.-(j-2*k)*p-k*joined
        data.append(dict(section=row['section'],angleDeg=row['angleDeg'],n=j,singleRate=p,
                         pairDamage=joined,increment=extra,paired=k,single=j-2*k,
                         reserve=before,initial=b,after=before-b,survives=int(before>b)))
    return data


def weld_contrast():
    from response import index
    from paths import section_labels
    site = 'TC1-18/0'
    point = section_labels(INPUT,index(INPUT)[2])['DNV'].index(site)
    theta = -21.7535
    a = np.deg2rad(theta)
    with np.load(INPUT/'histories'/'W225.npz') as z:
        size = max(1.,z['DNV_thickness'][point]/25.)**.2
    t = size*np.array([np.cos(a)**2,np.sin(a)**2,np.sin(2*a)])
    series = sequences(INPUT,'D2')
    traces = [block['DNV'][:,point]@t for block in series]
    def trial(e):
        record = dict(station=site,angleDeg=theta,errorMPa=e)
        for j,key in enumerate(('H','R')):
            first = traces[j].copy()
            repeat = traces[j+2].copy()
            assert np.allclose(first[-len(repeat):],repeat,rtol=0.,atol=1.e-9)
            z = np.zeros_like(repeat)
            z[np.argmax(repeat)] = e*(1-2*j)
            z[np.argmin(repeat)] = -e*(1-2*j)
            first[-len(repeat):] += z
            repeat += z
            initial = damage(first,'weld')
            rate = damage(repeat,'weld')
            record[key+'RangeMPa'] = np.ptp(repeat)
            record[key+'Initial'] = initial
            record[key+'Rate'] = rate
            record[key+'Life'] = 1.+(1.-initial)/rate
        record['pointRatio'] = record['RLife']/record['HLife']
        return record
    lo,hi = 0.,.04
    assert trial(lo)['pointRatio']<1.<trial(hi)['pointRatio']
    for _ in range(52):
        mid = (lo+hi)/2.
        if trial(mid)['pointRatio']<1.:
            lo = mid
        else:
            hi = mid
    return [trial(e) for e in sorted([0.,.005,.01,.015,hi,.02,.025])]


def main(results, out):
    export(out/'shank_transfer.csv',gauge_transfer(results))
    export(out/'paired_blocks.csv',prior_pairs(out))
    export(out/'toe_extrema.csv',weld_contrast())
    export(out/'zero_prior.csv',zero_prior(results/'engineering'))
    export(out/'thread_strength.csv',thread_strength(out))
    allocation_checks(out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    main(args.results,args.out)
