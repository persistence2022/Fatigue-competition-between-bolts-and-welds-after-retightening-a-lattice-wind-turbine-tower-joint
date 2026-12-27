import argparse
import itertools
import re
from collections import defaultdict
from pathlib import Path
from math import fsum
import numpy as np
from timing import INPUT, rows, export
from window_selection import load_records
from record_bounds import BM, HIGH, BASE, PADDING, major, support, half_cycles


def excess(signal, radius, bands):
    centre = np.zeros((signal.shape[1], len(bands)))
    plus = np.full_like(centre, -np.inf)
    minus = np.full_like(centre, -np.inf)
    for k, jump in enumerate(np.diff(signal, axis=0)):
        delta = jump[:, None]
        cost = radius[k, :, None] - bands / 2
        left = minus + cost
        right = plus + cost
        centre, plus, minus = (
            np.maximum(centre, np.maximum(left, right)),
            np.maximum(plus, np.maximum(centre, left) + cost) + delta,
            np.maximum(minus, np.maximum(centre, right) + cost) - delta)
    return np.maximum(centre, np.maximum(plus, minus) + radius[-1, :, None] - bands / 2)


def bound(signal, radius, divisions):
    width = np.max(signal + radius, axis=0) - np.min(signal - radius, axis=0)
    step = BM / divisions
    grid = np.arange(0, int(np.ceil(width.max() / step)) + 2, dtype=float) * step
    assert grid[-1] > max(width)
    slopes = np.diff(major(grid / BM)) / step
    jumps = np.diff(np.r_[0., slopes])
    assert min(jumps) > -1.e-9
    values = excess(signal, radius, grid[:-1])
    return .5 * HIGH * ((values + 1.e-7) @ np.maximum(0., jumps)) * (1. + 1.e-9)


def finite_example():
    raw = np.array([0., 2., 1., 4., 4., 1., 3., 0.])
    bands = np.array([0., 0.1, .5, 1., 1.8, 2., 3., 4., 4.5, 6.])
    radii = np.array([.1, .25, .6, .15, .55, .25, 0., .51])
    values = []
    def exact(s):
        return np.maximum(0., half_cycles(s)[:, None] - bands).sum(axis=0)
    for errors in itertools.product([-1., 1.], repeat=len(raw)):
        values.append(exact(raw + radii * errors))
    nominal = excess(raw[:, None], np.zeros((len(raw), 1)), bands)[0]
    upper = excess(raw[:, None], radii[:, None], bands)[0]
    assert np.allclose(nominal, exact(raw), rtol=0., atol=1.e-12)
    assert np.allclose(upper, np.max(values, axis=0), rtol=0., atol=1.e-12)


def cap(data, region, cells, allowance, divisions):
    assert allowance in ('base', 'extended', 'pooledPositive', 'trainingPositive', 'bothSides')
    records = []
    batches = defaultdict(list)
    for ix, (tag, loads) in enumerate(data):
        dlc = tag['dlc']
        assert region[ix]['member'] == tag['member'] and region[ix]['dlc'] == dlc
        r = dict(member=tag['member'], dlc=dlc, key=tag['key'], weight=float(tag['occurrence']),
                 toeLo=float(region[ix]['toeLo']), samples=len(loads))
        ticket = re.fullmatch(r'[\d.]+[a-zA-Z]?d(-?\d+)v(\d+)(?:_s(\d+))?', r['key'])
        assert ticket
        r.update(zip(('dTag', 'vTag', 'sTag'), ticket.groups('')))
        assert r['weight'] == float(region[ix]['weight'])
        for group in ('M04', 'other'):
            r[group + 'Rank'] = float(region[ix][group + '_' + allowance])
            r[group + 'Upper'] = r[group + 'Rank']
            r[group + 'Time'] = ''
        records.append(r)
        batches[len(loads)].append(ix)
    for all_ids in batches.values():
        for part in range(0, len(all_ids), 40):
            ids = all_ids[part:part+40]
            stress = []
            error = []
            for ix in ids:
                tag, loads = data[ix]
                a = cells[tag['dlc']]
                points = np.array([[float(r['q']),float(r['torqueMNm'])]for r in a])
                x = loads[:,1:] / [-33700., 1000.]
                inside, beyond = support(x, points)
                assert int(beyond.sum()) == int(region[ix]['beyondTrainingRange'])
                shift = (~inside).astype(float) + 6.6 * beyond
                if allowance == 'base':
                    shift.fill(0.)
                if allowance == 'pooledPositive':
                    shift[x[:, 0] > float(region[ix]['pooledUpper']) + 1.e-10] += 15.4
                if allowance == 'trainingPositive':
                    shift[x[:, 0] > float(region[ix]['trainingUpper']) + 1.e-10] += 15.4
                if allowance == 'bothSides':
                    shift[beyond] += 4.4
                for ig, names in enumerate([('M04q','M04t'),('otherQ','otherT')]):
                    q, torque = (x * [float(a[0][k]) for k in names]).T
                    stress.extend([q + torque, q - torque])
                    error.extend([BASE[ig] + shift + PADDING] * 2)
            result = bound(np.stack(stress, axis=1), np.stack(error, axis=1), divisions)
            best = result.reshape(len(ids), 2, 2).max(axis=2)
            for ix, pair in zip(ids, best):
                for group, value in zip(('M04','other'), pair):
                    records[ix][group + 'Time'] = value
                    records[ix][group + 'Upper'] = min(records[ix][group + 'Rank'], value)
    return records


def assign(b, l, w, groups):
    def total(v, x):
        return fsum(v * x)
    def priority(t):
        rank = b - t * l
        z = w.copy()
        for ids in groups:
            z[ids[np.argsort(rank[ids], kind='stable')]] = np.sort(w[ids])
        return z
    assert min(l) >= 0. and min(w) > 0. and l.max() > 0.
    ratio = total(w, b) / total(w, l)
    trial = ratio
    for _ in range(64):
        z = priority(trial)
        best = total(z, b) / total(z, l)
        if abs(best - trial) < 2.e-14 * max(1., abs(best)):
            break
        trial = best
    else:
        raise ValueError('No stationary allocation')
    assert best >= ratio - 1.e-13
    assert abs(total(priority(best), b - best*l)) <= 1.e-11 * total(z, b)
    return ratio, best, z


def aggregate(data, scenario, divisions):
    w = np.array([r['weight'] for r in data])
    l = np.array([r['toeLo'] for r in data])
    dlc = np.array([r['dlc'] for r in data])
    labels = sorted(set(dlc))
    result = []
    for retained in ['all', 'omit1.2'] + labels:
        keep = np.ones(len(l), dtype=bool) if retained == 'all' else (
            dlc != 'dlc1.2' if retained == 'omit1.2' else dlc == retained)
        ix = [np.flatnonzero(dlc[keep] == k) for k in labels if k in dlc[keep]]
        if not l[keep].max():
            raise ValueError('The toe lower bound vanishes for ' + retained)
        for g in ['M04', 'other']:
            for name in ['Rank', 'Time', 'Upper']:
                b = np.array([r[g + name] for r in data])[keep]
                ratio, best, z = assign(b, l[keep], w[keep], ix)
                result.append(dict(scenario=scenario, divisions=divisions, records=retained,
                                   group=g, method=name, n=len(b), boltHi=fsum(w[keep]*b),
                                   toeLo=fsum(w[keep]*l[keep]), ratio=ratio, permuted=best,
                                   boltAtMaximum=fsum(z*b), toeAtMaximum=fsum(z*l[keep]),
                                   nTighter=sum(r[g + 'Time'] < r[g + 'Rank'] for r, k in zip(data, keep) if k)))
                if retained == 'all' and name == 'Upper':
                    for r, value in zip(data, z):
                        r[g + 'AtMaximum'] = value
    return result



def weight_scale(data, scenario, divisions):
    result = []
    for group in ('M04', 'other'):
        for method in ('Rank', 'Upper'):
            for allocation in ('archived', 'permuted'):
                margins = {}
                for dlc in sorted({r['dlc'] for r in data}):
                    subset = [r for r in data if r['dlc'] == dlc]
                    loss = np.array([r[group+method] - r['toeLo'] for r in subset])
                    w = np.array([r['weight'] for r in subset])
                    if allocation == 'permuted':
                        w = np.sort(w)
                        loss = np.sort(loss)
                    margins[dlc] = fsum(w*loss)
                one = margins.pop('dlc1.2')
                other = fsum(margins.values())
                cutoff = max(0., -other / one) if one < 0. else ''
                result.append(dict(scenario=scenario, divisions=divisions, group=group,
                                   method=method, allocation=allocation, gap12=one, gapRest=other,
                                   multiplierAtEquality=cutoff))
    return result


def main(results, out):
    finite_example()
    out.mkdir(exist_ok=True, parents=True)
    points = rows(out / 'support_points.csv')
    cells = {k: [r for r in points if r['dlc'] == k] for k in sorted(set(r['dlc'] for r in points))}
    data = list(zip(*load_records(INPUT / 'loading/inputs')))
    region = rows(out / 'load_regions.csv')
    assert len(region) == len(data) == 342
    assert len({t['key'] for t, x in data}) == 342
    cases = [(k, 32) for k in ('base', 'extended', 'pooledPositive', 'trainingPositive', 'bothSides')]
    cases.append(('extended', 64))
    totals, records, scales = [], [], []
    for scenario, divisions in cases:
        curves = cap(data, region, cells, scenario, divisions)
        totals.extend(aggregate(curves, scenario, divisions))
        scales.extend(weight_scale(curves, scenario, divisions))
        records.extend(dict(scenario=scenario, divisions=divisions, **r) for r in curves)
    export(out / 'record_caps.csv', records)
    export(out / 'allocation_extrema.csv', totals)
    export(out / 'case_weight.csv', scales)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    opt = parser.parse_args()
    main(opt.results, opt.out)

