from pathlib import Path
from math import fsum
import argparse
import numpy as np
from timing import INPUT, rows, export
from window_selection import load_records
from record_bounds import BASE, BM, HIGH, PADDING, major, half_cycles, support


SCENARIOS = (
    ('base', 0., 0., 0., 0.),
    ('extended', 1., 6.6, 6.6, 6.6),
    ('pooledPositive', 1., 6.6, 6.6, 22.),
    ('trainingPositive', 1., 6.6, 22., 22.),
    ('bothSides', 1., 11., 11., 11.)
)


def probe_balance(results, out):
    points = rows(out / 'points.csv')
    site, = [r for r in points if r['index0'] == '39' and int(r['n']) == 44521]
    n = int(site['n'])
    p, bh, br, uh, ur = [float(site[k]) for k in ('p', 'bH', 'bR', 'uH', 'uR')]
    capacity = 1 - n * p
    actions = rows(results / 'actions/full_actions.csv')
    rate_limits = rows(out / 'rate_limits.csv')
    data = []
    for view in ('normal', 'sector'):
        item, = [r for r in actions if r['view'] == view and int(r['n']) == n
                 and r['local'] == '0.0001' and r['curve'] == 'W3' and r['rule'] == 'finite']
        th, tr = float(item['H']), float(item['R'])
        reserve = capacity - bh - (th - 1) * uh
        margin = (br - bh) + (th - 1) * (ur - uh) - reserve
        assert capacity > max(bh, br)
        assert abs(margin / ur / th - (1 - tr / th)) < 1.e-7
        for row in (r for r in rate_limits if r['view'] == view):
            a = float(row['chargeFraction'])
            first = ur + a * (br - ur)
            limit = (capacity - first) / ((th - 1) * ur)
            assert abs(limit - float(row['rateLimit'])) < 1.e-8
            prior = n * p
            balance = (1 - first - (th - 1) * ur) / prior
            survival = (1 - first) / prior
            assert 0. < balance < survival and limit > 0.
            earlier = 1 - first - prior * (1 - 1.e-5)**3
            later = 1 - first - prior * (1 + 1.e-5)**3
            data.append(dict(view=view, n=n, section=40, angleDeg=site['azimuth'],
                             priorRate=p, reserveBefore=capacity, heldLife=th, heldReserve=reserve,
                             extraInitial=br-bh, saved=(th-1)*(uh-ur), excess=margin,
                             lossProbes=margin/ur, lossFraction=margin/(ur*th), chargeFraction=a,
                             firstDamage=first, limitingMultiplier=limit,
                             equalStressPpm=1.e6 * (balance**(1/3) - 1),
                             exhaustStressPpm=1.e6 * (survival**(1/3) - 1),
                             ratioMinus10Ppm=(1 + earlier / ur) / th,
                             afterPlus10Ppm=1.e6 * later))
    export(out / 'probe_balance.csv', data)


def corner_bounds(signal, lengths, base):
    ranges = half_cycles(signal)
    ends = np.minimum(len(signal) - 1, lengths)
    allowance = np.asarray([s[1:] for s in SCENARIOS])
    small, negative, positive, extreme = allowance.T
    extra = [small + extreme, small + positive, small + negative, small, np.zeros(len(small))]
    damage = np.zeros(len(small))
    for a, b, shift in zip(ends, ends[1:], extra):
        if a >= b:
            continue
        offset = 2 * (base + shift) + PADDING
        subset = ranges[a:b]
        damage += major((subset + offset[:, None]) / BM).sum(axis=1)
        damage += (b-a-len(subset)) * major(offset / BM)
    return .5 * HIGH * (1. + 1.e-9) * damage


def contributions(records, fields, out):
    sums = []
    total_weight = fsum(float(r['weight']) for r in records)
    for label in ('Base', 'Extra'):
        def weighted(data):
            return np.array([fsum(float(v['weight'])*float(v[k]) for v in data)
                             for k in ('toeLo', 'M04'+label, 'other'+label)])
        total = weighted(records)
        for dlc in sorted(fields):
            part = [v for v in records if v['dlc'] == dlc]
            rest = [v for v in records if v['dlc'] != dlc]
            same = weighted(part)
            other = weighted(rest)
            lower = np.array([same[0]-b for b in same[1:]])
            opposite = np.array([b-other[0] for b in other[1:]])
            assert np.allclose(total, same + other, rtol=1.e-12, atol=1.e-16)
            counts = sum(max(float(v['M04'+label]), float(v['other'+label])) <
                         float(v['toeLo']) for v in part)
            weight = fsum(float(v['weight']) for v in part)
            sums.append(dict(dlc=dlc, case=label, records=len(part), bothBelow=counts,
                             occurrenceWeight=weight, weightShare=weight/total_weight,
                             toeShare=same[0]/total[0], M04share=same[1]/total[1],
                             otherShare=same[2]/total[2], M04ratio=same[1]/same[0],
                             otherRatio=same[2]/same[0], M04omit=other[1]/other[0],
                             otherOmit=other[2]/other[0], M04margin=same[0]-same[1],
                             otherMargin=same[0]-same[2], M04equal=opposite[0]/lower[0],
                             otherEqual=opposite[1]/lower[1]))
    export(out / 'case_contributions.csv', sums)


def load_regions(out):
    points = rows(out / 'support_points.csv')
    records = rows(out / 'support_records.csv')
    info, data = load_records(INPUT / 'loading/inputs')
    groups = {r['dlc'] for r in points}
    contributions(records, groups, out)
    pooled = max(float(r['q']) for r in points)
    slope = max(float(r['M04q']) for r in points)
    ramp, = rows(out / 'affine_limit.csv')
    dq = float(ramp['q2']) - float(ramp['q0'])
    ds = float(ramp['s2']) - float(ramp['s0'])
    residual = max(0., abs(ds) - slope * abs(dq))
    export(out / 'ramp_scale.csv', [dict(maxSlope=slope, deltaQ=dq, deltaStressMPa=ds,
                                         linearLimitMPa=abs(dq)*slope, residualSpanMPa=residual,
                                         minPeakErrorMPa=residual/2)])
    detail = []
    assert len(info) == len(data) == len(records) == 342
    for row, raw, rec in zip(info, data, records):
        tag = row['dlc']
        assert row['member'] == rec['member'] and tag == rec['dlc']
        train = sorted([p for p in points if p['dlc'] == tag], key=lambda z: int(z['vertex']))
        poly = np.array([[float(r['q']), float(r['torqueMNm'])] for r in train])
        loads = raw[:, 1:] / [-33700., 1000.]
        inside, beyond = support(loads, poly)
        over = np.sum(loads[:, 0] > pooled + 1.e-10)
        positive = np.sum(loads[:, 0] > poly[:, 0].max() + 1.e-10)
        lengths = [0, over, positive, int(beyond.sum()), int((~inside).sum()), len(loads)-1]
        assert over <= positive <= lengths[3] <= lengths[4]
        assert lengths[3:5] == [int(rec['outsideBending']), int(rec['outsideHull'])]
        result = dict(dlc=tag, member=row['member'], weight=rec['weight'], samples=len(loads),
                      trainingUpper=poly[:, 0].max(), pooledUpper=pooled,
                      beyondTrainingUpper=positive, beyondPooledUpper=over,
                      beyondTrainingRange=lengths[3], toeLo=rec['toeLo'])
        for group, keys, floor in [('M04', ['M04q', 'M04t'], BASE[0]),
                                   ('other', ['otherQ', 'otherT'], BASE[1])]:
            q, t = (loads * [float(train[0][k]) for k in keys]).T
            values = np.maximum(corner_bounds(q+t, lengths, floor),
                                corner_bounds(q-t, lengths, floor))
            target = [float(rec[group + name]) for name in ('Base', 'Extra')]
            assert np.allclose(values[:2], target, rtol=1.e-10, atol=1.e-18)
            for i, test in enumerate(SCENARIOS):
                result[group+'_'+test[0]] = values[i]
        detail.append(result)
    export(out / 'load_regions.csv', detail)
    totals = []
    for dlc in sorted(groups) + ['All']:
        take = [r for r in detail if dlc == 'All' or r['dlc'] == dlc]
        def total(key):
            return fsum(float(r[key])*float(r['weight']) for r in take)
        lower = total('toeLo')
        for name, h, lo, pos, top in SCENARIOS:
            a = 'M04_' + name
            b = 'other_' + name
            n = sum(max(r[a], r[b]) < float(r['toeLo']) for r in take)
            totals.append(dict(dlc=dlc, allowance=name, records=len(take), hullMPa=h,
                               negativeMPa=lo, positiveMPa=pos, highMPa=top,
                               aboveTraining=sum(r['beyondTrainingUpper'] for r in take),
                               abovePooled=sum(r['beyondPooledUpper'] for r in take),
                               M04ratio=total(a)/lower, otherRatio=total(b)/lower, bothBelow=n))
    export(out / 'regional_bounds.csv', totals)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    probe_balance(args.results, args.out)
    load_regions(args.out)

