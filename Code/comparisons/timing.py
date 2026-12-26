from pathlib import Path
import argparse
import csv
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'Code' / 'models'))
from continuation import sequences
from range_enclosure import bound, coefficients, quantization
from prior_comparison import load_block

INPUT = ROOT / 'Inputs'
LAWS = json.loads((INPUT / 'intervention/kk_pair/sn/curves.json').read_bytes())
LAW = LAWS['main_W3']
MARGIN = 5e-10
KNOTS = (44000, 44520, 44521)
ERR = 0.01
VIEWS = ('normal', 'sector')
COUNTS = ('window', 'cyclic')
CASES = ['D' + str(j) for j in range(1, 8)] + ['D2p3', 'coupledD2', 'slipD2']

def rows(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def export(p, data):
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)

def fixed(history, azimuth, rounding=False, new=False, closed=False):
    beam = history['beam'][:, 39:40]
    values = coefficients(beam, 'main', None)
    pad = quantization(beam, 'main') if rounding else None
    rates = bound(values, np.array([0]), np.array([azimuth]), 0., LAW, pad,
                  closed=closed, state_error=ERR if new else 0.)[-1, :, 0]
    assert rates[1] >= rates[0] >= 0.
    return rates[0] * (1. - MARGIN)

def weld_value(history, thick, view, new=False, closed=False):
    pos, angle = (607, 0.) if view == 'normal' else (1217, -21.65)
    tensor = history['DNV'][:, pos:pos+1]
    values = coefficients(tensor, 'DNV', thick[pos:pos+1])
    limits = bound(values, np.array([0]), np.array([angle]), 0., LAWS['weld'], None,
                   closed=closed, state_error=ERR if new else 0.)[0, :, 0]
    assert limits[1] >= limits[0] > 0.
    return limits[0] * (1. - MARGIN)

def population(data, tag):
    return {(r['count'], r['group'], r['arm'], float(r['n'])):
            (float(r['lo']), float(r['hi'])) for r in data
            if r['case'] == tag and float(r['errorMPa']) == ERR}

def chord(n, values):
    assert KNOTS[0] <= n <= KNOTS[-1]
    a, b = (KNOTS[:2] if n <= KNOTS[1] else KNOTS[1:])
    return ((b - n) * values[a] + (n - a) * values[b]) / (b - a)

def evaluate(inputs, sequence, name, scale, pop, endpoints, coefficients_out):
    prior = inputs[1] if scale != 'reference' else inputs[0]
    azimuth = -141.41382 if scale != 'reference' else -141.4157
    p = fixed(prior, azimuth, rounding=(scale == 'reference'))
    m = 3 if name == 'D2p3' else 1
    states = {}
    for count in COUNTS:
        for j, arm in enumerate('HR'):
            b = fixed(sequence[j], azimuth, new=True)
            u = fixed(sequence[j + 2], azimuth, new=True, closed=(count == 'cyclic'))
            assert u > 0
            slopes = [endpoints[k][0] / k for k in KNOTS]
            assert max(slopes) - min(slopes) < 1.e-10
            coefficients_out.append(dict(case=name, scale=scale, count=count, arm=arm, site='M04/40', azimuth=azimuth,
                                         m=m, pLo=p, bLo=b, uLo=u, errorMPa=ERR))
            for view in VIEWS:
                thick = prior['DNV_thickness']
                wp = weld_value(prior, thick, view)
                wb = weld_value(sequence[j], thick, view, new=True)
                wu = weld_value(sequence[j+2], thick, view, new=True, closed=(count == 'cyclic'))
                site, angle = ('DB3-04/2', 0.) if view == 'normal' else ('TC1-18/0', -21.65)
                coefficients_out.append(dict(case=name, scale=scale, count=count, arm=arm, site=site,
                                             azimuth=angle, m=m, pLo=wp, bLo=wb, uLo=wu, errorMPa=ERR))
                lower = {}
                for group in ('M04', 'other', 'side', view):
                    lower[group] = {k: pop[count, group, arm, endpoints[k][1]][0] for k in KNOTS}
                for n in [44000] + list(range(44500, 44522)):
                    start = max(k for k in KNOTS if k <= n)
                    nmin, nmax = (chord(n, {k: endpoints[k][i] for k in KNOTS}) for i in (0, 1))
                    lo = {g: chord(n, v) * (1. - MARGIN) for g, v in lower.items()}
                    hi = {g: pop[count, g, arm, endpoints[start][0]][1] * (1. + MARGIN) for g in lower}
                    line = (m + (1. - b - nmin * p) / u) * (1. + MARGIN)
                    weldline = (m + (1. - wb - nmin * wp) / wu) * (1. + MARGIN)
                    assert line > m and weldline > m
                    hi[view] = min(hi[view], weldline)
                    hi['M04'] = min(hi['M04'], line)
                    assert all(m < lo[g] <= hi[g] for g in lower)
                    compLo = min(v for g, v in lo.items() if g != 'M04')
                    compHi = min(v for g, v in hi.items() if g != 'M04')
                    options = ' '.join(g for g in lower if lo[g] <= min(hi.values()))
                    rec = dict(lo=min(lo.values()), hi=min(hi.values()), targetLo=lo['M04'],
                               targetHi=hi['M04'], rivalLo=compLo, rivalHi=compHi,
                               atFibreHi=line, atWeldHi=weldline, candidates=options)
                    states.setdefault((count, view, n), dict(case=name, scale=scale, count=count, view=view,
                                                             n=n, nLo=nmin, nHi=nmax, errorMPa=ERR))
                    states[count, view, n].update({arm + key: x for key, x in rec.items()})
    for row in states.values():
        row['RHlo'] = row['Rlo'] / row['Hhi']
        row['RHhi'] = row['Rhi'] / row['Hlo']
        row['ratioToFibreLo'] = row['Rlo'] / row['HatFibreHi']
        row['advantageHeadroom'] = row['Rlo'] - 1.10 * row['HatFibreHi']
        row['lossHeadroom'] = row['Hlo'] - row['RatFibreHi']
        row['weldHeadroom'] = row['Hlo'] - row['RatWeldHi']
    return list(states.values())


def local_curve(prior, sequence, results, intervals):
    from continuation import examine
    from paths import section_labels
    from response import index
    from evidence import project, rain
    from mixture import rotate
    labels = section_labels(INPUT, index(INPUT)[2])
    assert labels['DNV'][607] == 'DB3-04/2' and labels['DNV'][1217] == 'TC1-18/0'
    floor, = [float(r['low']) for r in rows(results / 'bounds/full_populations.csv')
              if r['key'] == 'prior' and r['group'] == '04' and r['mode'] == 'quantized']
    ages = tuple(range(44500, 44522))
    all_sections = examine(INPUT, prior, sequence, 'M04', LAW, labels['main'],
                           floor, 10, 1, ERR, ages=ages)
    angles = {(r['n'], r['count'], r['arm']): r for r in all_sections}
    assert len(angles) == len(all_sections) == 4 * len(ages)
    target = {(r['n'], r['count']): r for r in intervals if r['case'] == 'D2' and r['view'] == 'normal'}
    azimuth = -141.4157
    def trace(x):
        return project(x, 'main', 39, 0, azimuth, None)
    p = rain(trace(prior), LAW)
    bH, bR = [rain(trace(x), LAW) for x in sequence[:2]]
    local = []
    for count in COUNTS:
        def charge(x):
            y = trace(x)
            return rain(rotate(y) if count == 'cyclic' else y, LAW)
        uH, uR = [charge(x) for x in sequence[2:]]
        assert 0 < uR < uH and bR > bH
        ratio = uR / uH
        switch = (bR - ratio * bH) / (1 - ratio)
        nstar = (1 - switch) / p
        for n in ages:
            row = target[n, count]
            record = dict(case='D2', count=count, n=n, site='M04/40', azimuth=azimuth, p=p,
                          bH=bH, bR=bR, uH=uH, uR=uR, rateRatio=ratio, reserve=1-n*p,
                          switchReserve=switch, switchN=nstar)
            for arm, b, u in [('H', bH, uH), ('R', bR, uR)]:
                life = 1 + (1 - n*p - b) / u
                direct = angles[n, count, arm]
                assert direct['lo'] <= direct['sampleHorizon'] <= direct['hi']
                assert direct['lo'] <= life <= row[arm + 'atFibreHi']
                assert row[arm + 'targetLo'] <= direct['sampleHorizon']
                assert direct['lo'] <= row[arm + 'targetHi']
                assert direct['position'] == 'M04/40'
                record.update({arm+'fixed': life, arm+'lo': direct['lo'], arm+'hi': direct['hi'],
                               arm+'sample': direct['sampleHorizon'], arm+'angle': direct['angle']})
            assert (n < nstar) == (record['Rfixed'] > record['Hfixed'])
            local.append(record)
    return local

def signs(bands):
    bounds = []
    for name, scale in [('D2', 'reference'), ('D2p3', 'reference'), ('coupledD2', 'reference'),
                        ('coupledD2', 'fraction'), ('slipD2', 'reference')]:
        for count in COUNTS:
            for view, mode, a, b, threshold, lower, upper in [
                ('normal', 'gain', 44509, 44510, 1.1, 'Rlo', 'HatFibreHi'),
                ('sector', 'loss', 44509, 44510, 1., 'Hlo', 'RatWeldHi'),
                ('normal', 'loss', 44518 if name == 'slipD2' else 44517, 44521, 1., 'Hlo', 'RatFibreHi'),
                ('sector', 'loss', 44518 if name == 'slipD2' else 44517, 44521, 1., 'Hlo', 'RatFibreHi')]:
                test = [r for r in bands if (r['case'], r['scale'], r['count'], r['view']) ==
                        (name, scale, count, view) and r['n'] in {a, b, *[k for k in KNOTS if a < k < b]}]
                assert len(test) == (2 if b < 44520 else 3)
                margin = min(r[lower] - threshold * r[upper] for r in test)
                assert margin > 0
                factor = min(r[lower] / r[upper] for r in test)
                bounds.append(dict(case=name, scale=scale, count=count, view=view, nStart=a,
                                   nEnd=b, sign=mode, side='lower' if mode == 'gain' else 'upper',
                                   boundRH=factor if mode == 'gain' else 1/factor,
                                   threshold=threshold, minDifference=margin, positiveTerm=lower,
                                   negativeTerm=upper, errorMPa=ERR))
    return bounds

def main(results, out):
    all_cases = rows(results / 'engineering/continuation_groups_large.csv')
    matched = rows(results / 'engineering/matched_points.csv')
    horizons = rows(results / 'engineering/matched_horizons.csv')
    prior = dict(np.load(INPUT / 'histories/W225.npz'))
    matched_prior = load_block(INPUT)
    inputs = (prior, matched_prior)
    coefficients_out = []
    bands = []
    for tag in CASES:
        path = sequences(INPUT, tag)
        same = {k: (float(k), float(k)) for k in KNOTS}
        bands.extend(evaluate(inputs, path, tag, 'reference', population(all_cases, tag), same, coefficients_out))
        if tag == 'coupledD2':
            for mode in ['fraction', 'absolute']:
                ends = {int(r['n']): (float(r['nLo']), float(r['nHi'])) for r in horizons
                        if r['scale'] == mode and int(r['n']) in KNOTS and float(r['errorMPa']) == ERR}
                assert set(ends) == set(KNOTS)
                bands.extend(evaluate(inputs, path, tag, mode, population(matched, tag), ends, coefficients_out))
    out.mkdir(exist_ok=True, parents=True)
    export(out / 'timing_sections.csv', local_curve(prior, sequences(INPUT, 'D2'), results, bands))
    export(out / 'timing_intervals.csv', signs(bands))
    export(out / 'timing.csv', bands)
    export(out / 'timing_fibres.csv', coefficients_out)

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    main(args.results, args.out)
