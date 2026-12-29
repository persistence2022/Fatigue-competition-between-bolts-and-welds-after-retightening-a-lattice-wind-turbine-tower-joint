import argparse
import itertools
import random
from pathlib import Path

import numpy as np

from timing import INPUT, export, rows
from record_bounds import BASE, BM, HIGH, PADDING, half_cycles, major, support
from record_order import bound, excess
from intervention_checks import limits, outcomes, record_groups, upper
from window_selection import load_records


def ranges(samples):
    seq = [v for v, _ in itertools.groupby(samples)]
    if len(seq) < 2:
        return []
    turns = [z for a, z, b in zip(seq, seq[1:], seq[2:]) if z > max(a, b) or z < min(a, b)]
    stack, result = [], []
    for point in [seq[0], *turns, seq[-1]]:
        stack.append(point)
        while len(stack) >= 3:
            a, b, c = stack[-3:]
            if abs(c - b) < abs(b - a):
                break
            if len(stack) == 3:
                result.append(abs(b - a))
                del stack[0]
            else:
                result.extend([abs(b - a)] * 2)
                del stack[-3:-1]
    result.extend(abs(a - b) for a, b in zip(stack, stack[1:]))
    return sorted(result, reverse=True)


def example(out):
    centre = np.array([0., 1., 3., 2.])
    beta = 1.
    counts = []
    for d in itertools.product((-1., 1.), repeat=4):
        path = centre + d
        sizes = ranges(path)
        apart = sum(max(x - beta, 0.) for x in sizes)
        counts.append(dict(zip(['s0', 's1', 's2', 's3'], path),
                           halfRanges=' '.join('%g' % x for x in sizes),
                           threshold=beta, excess=apart, fifthPower=sum(x**5 for x in sizes)))
    best = excess(centre[:, None], np.ones((4, 1)), np.array([beta]))[0, 0]
    assert best == max(r['excess'] for r in counts) == 6.
    export(out / 'threshold_example.csv', counts)


def enumeration(out):
    bands = np.array([0., .125, .5, 1., 1.25, 2., 3., 5., 10.])
    cases = [(x, e) for x in itertools.product((-1., 0., 1.), repeat=4)
             for e in itertools.product((0., .5, 1.), repeat=4)]
    rng = random.Random(20261229)
    batches = [('factorial', cases)]
    for size in range(2, 10):
        generated = []
        for _ in range(40):
            x = [rng.randint(-4, 4) / 2 for _ in range(size)]
            e = [rng.choice([0., .125, .25, .5, .75, 1.]) for _ in x]
            generated.append((x, e))
        batches.append(('sampled', generated))
    summary = []
    for scheme, group in batches:
        base, radius = (np.asarray(v, dtype=float).T for v in zip(*group))
        n, m = base.shape
        dp = excess(base, radius, bands)
        worst = np.zeros_like(dp)
        vertices = 0
        for k, (x, e) in enumerate(group):
            choices = [(s - v, s + v) if v else (s,) for s, v in zip(x, e)]
            spectra = [ranges(trace) for trace in itertools.product(*choices)]
            vertices += len(spectra)
            values = np.array([v + [0.] * (n - 1 - len(v)) for v in spectra])
            worst[k] = np.maximum(0., values[:, :, None] - bands).sum(axis=1).max(axis=0)
        diff = np.abs(dp - worst)
        assert np.max(diff) == 0.
        summary.append(dict(design=scheme, samples=n, histories=m, vertices=vertices,
                            thresholds=len(bands), comparisons=m * len(bands),
                            maxAbsoluteDifference=float(np.max(diff))))
    export(out / 'threshold_extrema.csv', summary)


def bending_inputs(out, index, data):
    points = [x for x in rows(out / 'support_points.csv') if x['dlc'] == 'dlc2.4a']
    hull = np.array([[float(x['q']), float(x['torqueMNm'])] for x in points])
    regions = {x['member']: x for x in rows(out / 'load_regions.csv')}
    signals, budgets, above, blocks = [], [], [], []
    nr = np.arange(len(data[index[0]][1]) - 1)
    for k in index:
        tag, load = data[k]
        pair = load[:, 1:] / [-33700., 1000.]
        in_hull, beyond = support(pair, hull)
        pos = pair[:, 0] > np.max(hull[:, 0]) + 1.e-10
        assert pos.sum() == int(regions[tag['member']]['beyondTrainingUpper'])
        fixed = (~in_hull).astype(float) + 6.6 * (beyond & ~pos)
        on_count, off_count, high_count = (int(np.sum(t)) for t in (~in_hull, beyond, pos))
        fixed_rank = 2. * (nr < on_count) + 13.2 * ((nr >= high_count) & (nr < off_count))
        for g, keys in enumerate([('M04q', 'M04t'), ('otherQ', 'otherT')]):
            x, y = (pair * [float(points[0][s]) for s in keys]).T
            for s in (x + y, x - y):
                signals.append(s)
                budgets.append(BASE[g] + PADDING + fixed)
                above.append(pos)
                r = half_cycles(s)
                ordered = np.pad(r, (0, len(nr) - len(r))) + 2. * BASE[g] + PADDING + fixed_rank
                blocks.append((ordered, nr < high_count))
    signal = np.stack(signals, axis=1)
    budget = np.stack(budgets, axis=1)
    beyond_pos = np.stack(above, axis=1)
    rank, leading = (np.stack(t, axis=1) for t in zip(*blocks))
    assert int(beyond_pos.sum()) == 4 * 18913
    return signal, budget, beyond_pos, rank, leading


def bending_scan(out):
    records = rows(out / 'record_caps.csv')
    data = list(zip(*load_records(INPUT / 'loading/inputs')))
    index = [k for k, (v, x) in enumerate(data) if v['dlc'] == 'dlc2.4a']
    assert len(index) == 30
    signal, budget, high, rank, leading = bending_inputs(out, index, data)
    first, post = limits(out)
    result, brackets = [], []

    for divisions in (32, 64):
        base = [r for r in records if r['scenario'] == 'extended' and int(r['divisions']) == divisions]
        assert all(r['member'] == v['member'] for r, (v, _) in zip(base, data, strict=True))
        limits_per_record = upper(base)
        groups, weights, weld = record_groups(base)
        cache = {}

        def max_corners(z):
            return z.reshape(len(index), 2, 2).max(axis=-1).T

        def caps(extra):
            if extra not in cache:
                by_time = max_corners(bound(signal, budget + high * extra, divisions))
                sums = major((rank + (2. * extra) * leading) / BM).sum(axis=0)
                by_rank = max_corners(.5 * HIGH * (1. + 1.e-9) * sums)
                u = limits_per_record.copy()
                u[:, index] = np.minimum(by_rank, by_time)
                if extra == 6.6:
                    np.testing.assert_allclose(u, limits_per_record, rtol=1.e-9, atol=1.e-15)
                if extra == 22. and divisions == 32:
                    larger = [r for r in records if r['scenario'] == 'trainingPositive']
                    np.testing.assert_allclose(u[:, index], upper(larger)[:, index],
                                               rtol=1.e-9, atol=1.e-15)
                cache[extra] = u
            return cache[extra]

        for delta in (0., .25):
            def evaluate(extra):
                return list(outcomes(caps(extra), first, post, groups, weights, weld, delta))

            for extra in sorted(set([6.6, 15.9] + [j / 2. for j in range(14, 45)])):
                for bound_row in evaluate(extra):
                    result.append(dict(divisions=divisions, weightRadius=delta,
                                       extraMPa=extra, first=first, later=post, **bound_row))
            lo, hi = 6.6, 22.
            assert evaluate(lo)[1]['complete'] < 1. <= evaluate(hi)[1]['complete']
            while hi - lo > .0001:
                middle = (hi + lo) / 2.
                if evaluate(middle)[1]['complete'] < 1.:
                    lo = middle
                else:
                    hi = middle
            left, right = evaluate(lo)[1], evaluate(hi)[1]
            assert left['complete'] < 1. <= right['complete']
            brackets.append(dict(divisions=divisions, weightRadius=delta, lowMPa=lo,
                                 highMPa=hi, boundLow=left['complete'], boundHigh=right['complete'],
                                 M04low=left['M04'], M04high=right['M04'],
                                 otherLow=left['other'], otherHigh=right['other']))
    export(out / 'positive_bending.csv', result)
    export(out / 'screen_crossing.csv', brackets)


def mesh_alignment(source, out):
    def read(name, basis, key='ref'):
        return {(r['view'], int(float(r[key]))): r for r in rows(source / 'bounds' / (name + '.csv'))
                if r.get('scale', r.get('mode')) == basis and 44000 <= int(float(r[key])) <= 44524}
    ref = read('full_joint', 'quantized', 'n')
    count = read('prior_comparison', 'absolute')
    share = read('prior_scales', 'fractionRounded')
    perturbed = [read('prior_perturbation', opt) for opt in ('absolute', 'fractionRounded')]
    assert ref.keys() == count.keys() == share.keys()
    result = []
    for key in sorted(ref):
        view, n = key
        original, same, matched = ref[key], count[key], share[key]
        assert float(same['ageLo']) == float(same['ageHi']) == n
        lo = n * float(same['priorLo']) / float(original['priorHi'])
        hi = n * float(same['priorHi']) / float(original['priorLo'])
        np.testing.assert_allclose([lo, hi], [float(matched[t]) for t in ('ageLo', 'ageHi')],
                                   rtol=1.e-10, atol=1.e-8)
        record = dict(view=view, blocks=n, consumedLo=n/float(original['priorHi']),
                      consumedHi=n/float(original['priorLo']), matchedLo=lo, matchedHi=hi)
        for name, data, age in (('reference', original, (n, n)), ('count', same, (n, n)),
                                ('fraction', matched, (lo, hi))):
            assert age[1] < float(data['HendLo'])
            if data['RHLo']:
                assert age[1] < float(data['RendLo'])
                record[name + 'Lo'], record[name + 'Hi'] = float(data['RHLo']), float(data['RHHi'])
            else:
                assert age[0] >= float(data['RendHi']) and not data['RHHi']
                record[name + 'Lo'], record[name + 'Hi'] = '', ''
        for tag, data in zip(('countStress', 'fractionStress'), perturbed):
            extra = data.get(key)
            if extra:
                assert float(extra['errorMPa']) == .010
            record[tag + 'Lo'] = float(extra['RHLo']) if extra else ''
            record[tag + 'Hi'] = float(extra['RHHi']) if extra else ''
        assert 0 < record['consumedLo'] <= record['consumedHi'] < 1.0
        result.append(record)
    export(out / 'mesh_alignment.csv', result)


def main(results, out):
    mesh_alignment(results, out)
    example(out)
    enumeration(out)
    bending_scan(out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    options = parser.parse_args()
    main(options.results, options.out)
