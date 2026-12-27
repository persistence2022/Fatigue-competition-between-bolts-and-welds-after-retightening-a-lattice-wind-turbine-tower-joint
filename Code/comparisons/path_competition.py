import argparse
from pathlib import Path
import numpy as np
from timing import INPUT, LAWS, rows, export, sequences
from record_bounds import SITE
from response import index
from paths import section_labels


def law(key):
    r = LAWS[key]
    assert r['cutoff_MPa'] == 0 and r['slopes'] == [3, 5]
    return (r['lower_range_MPa'][0], *(10.**(-p) for p in r['log10A']))


def section_caps(beam, e, closed):
    s = beam[:, :240, :].astype(float)
    radius = 21.653
    area = np.pi * radius**2
    modulus = area * radius / 4
    def distance(y):
        return np.abs(y[:, :, 0])/area + np.hypot(y[:, :, 1], y[:, :, 2])/modulus + 2*e
    w = np.zeros(240)
    for k in range(len(s)-1):
        w = np.maximum(w, distance(s[k+1:] - s[k]).max(axis=0))
    variation = distance(np.diff(s, axis=0)).sum(axis=0)
    if closed:
        variation += distance(s[-1:] - s[:1])[0]
    knee, a, b = law('main_W3')
    large = np.maximum(b*knee**4, a*w**2)
    rate = np.where(w < knee, b*w**4, large)
    return .5 * variation * rate * (1.+1.e-9)


def toe_floor(dnv, i, scale, e, closed):
    x = dnv[:, i, 0].astype(float)*scale
    width = max(0., np.ptp(x)-2*e)
    knee, a, b = law('weld')
    f = min(b*width**5, a*knee**3) if width < knee else a*width**3
    assert f > 0.
    return (1. if closed else .5) * f * (1.-1.e-9)


def paths():
    idx = section_labels(INPUT, index(INPUT)[2])['DNV'].index(SITE)
    with np.load(INPUT / 'histories/W225.npz') as z:
        scale = max(1., z['DNV_thickness'][idx]/25.)**.2
    groups = {'M04': np.arange(30, 40), 'other': np.r_[0:30, 40:240], 'all': np.arange(240)}
    data = []
    for case in ['D' + str(k) for k in range(1, 8)]:
        seq = sequences(INPUT, case)
        for j, arm in enumerate('HR'):
            first, repeat = seq[j], seq[j+2]
            for e in (0., .01):
                initial = section_caps(first['beam'], e, False)
                for closed in (False, True):
                    name = 'cyclic' if closed else 'window'
                    upper = section_caps(repeat['beam'], e, closed)
                    toe = toe_floor(repeat['DNV'], idx, scale, e, closed)
                    for g, ids in groups.items():
                        i = ids[np.argmax(initial[ids])]
                        k = ids[np.argmax(upper[ids])]
                        data.append(dict(case=case, arm=arm, count=name, errorMPa=e, group=g,
                                         firstSection=i+1, firstHi=initial[i], laterSection=k+1,
                                         boltHi=upper[k], station=SITE, toeLo=toe, post=upper[k]/toe))
    return data


def competition(windows, ratios):
    data = []
    for g in ['M04', 'other', 'all']:
        for e in [0., .01]:
            w = [x for x in windows if x['group'] == g and x['errorMPa'] == e]
            assert len(w) == 28
            first = max(x['firstHi'] for x in w)
            later = max(x['post'] for x in w)
            for r in ratios:
                if r['records'] != 'all' or r['method'] != 'Upper' or g not in ['all', r['group']]:
                    continue
                if g == 'all' and r['group'] == 'M04':
                    continue
                match = [q for q in ratios if all(q[k] == r[k] for k in ('records', 'scenario', 'method', 'divisions'))
                         and (g == 'all' or q['group'] == g)]
                assert len(match) == (2 if g == 'all' else 1)
                for k in ['ratio', 'permuted']:
                    prior = max(float(u[k]) for u in match)
                    limit = first + max(prior, later)
                    data.append(dict(group=g, errorMPa=e, scenario=r['scenario'], divisions=r['divisions'],
                                     allocation='archived' if k == 'ratio' else 'permuted', prior=prior,
                                     firstHi=first, post=later, totalHi=limit,
                                     excludesMainFirst=int(limit < 1.), priorThreshold=1.-first-later))
    return data


def partial(caps, totals):
    from math import fsum
    data = []
    for r in totals:
        g = r['group']
        channel = ['M04', 'other'] if g == 'all' else [g]
        block = [v for v in caps if v['scenario'] == r['scenario'] and v['divisions'] == str(r['divisions'])]
        labels = sorted(set(v['dlc'] for v in block))
        assert len(block) == 342 and len(labels) == 7
        z = r['prior'] + 1.e-12
        additions = {}
        for group in channel:
            terms, balance = [], []
            for label in labels:
                a = [v for v in block if v['dlc'] == label]
                w = [float(v['weight']) for v in a]
                x = [float(v[group + 'Upper']) - z*float(v['toeLo']) for v in a]
                if r['allocation'] == 'permuted':
                    w.sort()
                    x.sort()
                balance.extend(k*y for k, y in zip(w, x))
                terms.extend(k*max(0., y) for k, y in zip(w, x))
            assert fsum(balance) <= 0.
            additions[group] = fsum(terms)
        source = max(additions, key=additions.get)
        penalty = additions[source]
        limit = r['firstHi'] + max(z, r['post']) + penalty
        data.append(dict(group=g, errorMPa=r['errorMPa'], scenario=r['scenario'], divisions=r['divisions'],
                         allocation=r['allocation'], ratio=z, firstHi=r['firstHi'], post=r['post'],
                         partialGroup=source, extra=penalty, totalHi=limit, excludesMainFirst=int(limit < 1.)))
    return data


def main(results, out):
    w = paths()
    ratios = rows(out / 'allocation_extrema.csv')
    export(out / 'path_bounds.csv', w)
    limits = competition(w, ratios)
    export(out / 'path_competition.csv', limits)
    export(out / 'partial_mixture.csv', partial(rows(out / 'record_caps.csv'), limits))


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--results', type=Path, required=True)
    cli.add_argument('--out', type=Path, required=True)
    opt = cli.parse_args()
    main(opt.results, opt.out)
