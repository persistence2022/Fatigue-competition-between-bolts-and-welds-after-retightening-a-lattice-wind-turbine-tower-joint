
import argparse
from pathlib import Path
import numpy as np
from timing import INPUT, LAWS, ERR, COUNTS, rows, export, population
from continuation import sequences, rates
from paths import section_labels
from response import index
from range_enclosure import coefficients, half_ranges, increment

AGES = (44509, 44510, 44517, 44521)


def channels(tensor, thickness, scale):
    if scale == 0.:
        x, _, z = np.moveaxis(tensor, -1, 0)
        factor = np.maximum(thickness / 25., 1.) ** .20
        return np.zeros_like(x), .90 * z * factor, x * factor, 1
    return coefficients(tensor * scale, 'DNV', thickness)


def projected(values, site, angle):
    a, b, c, k = values
    t = np.radians(angle * k)
    return a[:, site] + b[:, site]*np.sin(t) + c[:, site]*np.cos(t)


def surface_bounds(history, labels, scale):
    law = LAWS['weld']
    thickness = history[0]['DNV_thickness']
    samples = [channels(x['DNV'], thickness, scale) for x in history]
    half = 5.
    state = [(n, j, u) for n in AGES for j in (0,1) for u in (0,1)]
    angle = np.tile(np.arange(-90. + half, 90., 2*half), len(labels))
    sites = np.repeat(np.arange(len(labels)), int(90 / half))
    floors = np.zeros(len(state))
    caps = np.full(len(state), np.inf)
    candidates = {}
    for level in range(11):
        y = rates(samples, None, law, sites, angle, half, ERR)
        keep = np.zeros(len(angle), bool)
        for q, (n, k, j) in enumerate(state):
            r = 1. - n*y[0] - y[1+j]
            u = y[3 + 2*k + j]
            lo = np.maximum(r[1], 0.) / np.maximum(u[1], 1.e-100)
            hi = np.divide(r[0], u[0], out=np.full_like(r[0], np.inf), where=u[0] > 0.)
            assert np.all(lo <= hi)
            v = hi.argmin()
            floors[q] = max(floors[q], lo.min())
            if hi[v] < caps[q]:
                caps[q] = hi[v]
                candidates[q] = (int(sites[v]), float(angle[v]))
            live = lo <= caps[q] * (1. + 1.e-10)
            assert live.any()
            keep |= live
        if level < 10:
            half *= .5
            sites = np.repeat(sites[keep], 2)
            angle = (angle[keep,None] + np.array([-half, half])).ravel()
    assert np.all(floors > 0) and np.all(caps >= floors)
    records = []
    for q, (n, k, j) in enumerate(state):
        site, axis = candidates[q]
        vals = [projected(samples[i], site, axis) for i in (0,1+j,3+j)]
        ranges = np.ptp(vals[2])
        if k:
            vals[2] = np.roll(vals[2], -int(np.argmax(vals[2])))
            vals[2] = np.r_[vals[2], vals[2][0]]
        p, b, u = [.5*increment(half_ranges(x[:,None]), law).sum() for x in vals]
        point = 1. + (1. - n*p - b)/u
        lower = (1. + floors[q]) * (1. - 1.e-9)
        upper = (1. + caps[q]) * (1. + 1.e-9)
        assert lower <= point <= upper
        records.append(dict(n=n, count=COUNTS[k], arm='HR'[j], channel='mixed' if scale==0. else 'principal',
                            scale=scale, errorMPa=ERR, lower=lower, upper=upper, station=labels[site],
                            axisDeg=axis, rangeMPa=ranges, prior=p, initial=b, repeat=u, lifeAtAxis=point))
    return records


def spans(history, labels):
    ans = []
    for lab in ('TC1-18/0','TC1-18/1'):
        site = labels.index(lab)
        factor = max(1., history[0]['DNV_thickness'][site] / 25.) ** .20
        for arm, z in zip('HR',history[3:]):
            tensor = z['DNV'][:,site] * factor
            i, j = np.triu_indices(len(tensor),1)
            x, y, shear = (tensor[i]-tensor[j]).T
            centre = (x+y)/2
            radius = np.hypot((x-y)/2, shear)
            eig = np.abs(centre) + radius
            mix = np.hypot(x, .9*shear)
            m = int(np.argmax(eig))
            z = 1. if centre[m] >= 0 else -1.
            angle = .5*np.degrees(np.arctan2(2*z*shear[m], z*(x[m]-y[m])))
            ans.append(dict(station=lab, arm=arm, states=len(tensor), pairs=len(i), start=int(i[m]),
                            end=int(j[m]), principalAxisDeg=angle, principalRangeMPa=eig[m],
                            mixedRangeMPa=mix.max(), scaledPrincipalMPa=.9*eig[m]))
    return ans


def main(results, out):
    prior = dict(np.load(INPUT / 'histories/W225.npz'))
    history = [prior] + sequences(INPUT,'D2')
    labels = section_labels(INPUT, index(INPUT)[2])['DNV']
    export(out/'stress_increments.csv',spans(history,labels))
    bolted = {(int(r['n']),r['count']):r for r in rows(out/'timing.csv')
              if r['case']=='D2' and r['view']=='normal' and int(r['n']) in AGES}
    pop = population(rows(results/'engineering/continuation_groups_large.csv'),'D2')
    records = []
    summaries = []
    for scale in (0., .90, .80, .72):
        records.extend(surface_bounds(history,labels,scale))
    export(out/'projected_weld.csv',records)
    for (n, count), ref in bolted.items():
        for scale in (.72, .80, .90):
            row = dict(n=n, count=count, scale=scale, errorMPa=ERR)
            for arm in 'HR':
                parts = [r for r in records if r['n']==n and r['count']==count
                         and r['arm']==arm and r['scale'] in (0., scale)]
                assert len(parts)==2
                other = min(pop[count,group,arm,44521.][0] for group in ('other','side'))
                other *= 1.-1.e-9
                lo = [float(ref[arm+'targetLo'])] + [r['lower'] for r in parts]
                hi = [float(ref[arm+'targetHi'])] + [r['upper'] for r in parts]
                assert other > min(hi)
                row[arm+'lo'] = min(lo)
                row[arm+'hi'] = min(hi)
                row[arm+'otherLo'] = other
                row[arm+'candidates'] = ' '.join(g for g, x in zip(('M04','mixed','principal'),lo) if x<=min(hi))
            row['ratioLo'] = row['Rlo'] / row['Hhi']
            row['ratioHi'] = row['Rhi'] / row['Hlo']
            summaries.append(row)
    export(out/'projected_actions.csv',summaries)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    main(args.results, args.out)

