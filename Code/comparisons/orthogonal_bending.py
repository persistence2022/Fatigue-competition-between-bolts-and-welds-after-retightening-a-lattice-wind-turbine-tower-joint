import argparse
import hashlib
import io
import zipfile
from collections import defaultdict
from itertools import product
from pathlib import Path
import numpy as np
from timing import INPUT, rows, export
from record_bounds import BASE, PADDING, TOE_ERROR, LOW, TW, HIGH, BM
from record_bounds import major, minor, half_cycles, hull, support
from record_order import assign, bound

MREF = 33.7
LEVELS = (0.5, 1., 2., 3., 4.)
TAGS = ('M04', 'other')


def load_cases(source, out):
    folder = INPUT / 'loading' / 'inputs'
    stream = io.BytesIO(b''.join((folder / ('section_records.zip.part' + str(i))).read_bytes()
                                for i in range(1, 5)))
    samples = [p for p in rows(source / 'engineering' / 'vertices.csv') if p['case'] in ('D1','D2','D3','D4','D5','D6','D7')]
    assert len(samples) == 119
    pooled = hull([(float(p['q']), float(p['Mz_kNm']) / 1000.) for p in samples])
    cells = defaultdict(list)
    for v in rows(out / 'support_points.csv'):
        cells[v['dlc']].append(v)
    histories = []
    records = []
    with zipfile.ZipFile(stream) as archive:
        for row in rows(folder / 'record_index.csv'):
            member = row['member']
            dlc = row['dlc']
            values = np.load(io.BytesIO(archive.read(member)), allow_pickle=False)
            assert hashlib.sha256(values.tobytes()).hexdigest() == row['numeric_sha256']
            mx, my, mz = (values[:, 1:4] / 1.e6).T
            paired = np.column_stack((-my / MREF, mz))
            poly = np.array([[float(t['q']), float(t['torqueMNm'])] for t in cells[dlc]])
            keep, beyond = support(paired, poly)
            above = paired[:, 0] > poly[:, 0].max() + 1.e-10
            pooled_inside, _ = support(paired, pooled)
            matrix = np.column_stack((np.ones(len(mx)), my, mz))
            residual = mx - matrix @ np.linalg.lstsq(matrix, mx, rcond=None)[0]
            assert mx.std() > 0 and np.ptp(my) > 0
            weight = float(row['occurrence'])
            info = dict(dlc=dlc, member=member, samples=len(mx), weight=weight,
                        MxRangeMNm=np.ptp(mx), MyRangeMNm=np.ptp(my), rangeRatio=np.ptp(mx)/np.ptp(my),
                        residualSDRatio=residual.std()/mx.std(), outside=int((~keep).sum()),
                        outsideQ=int(beyond.sum()), aboveQ=int(above.sum()),
                        aboveWithinPool=int((above & pooled_inside).sum()),
                        abovePoolQ=int((paired[:, 0] > pooled[:, 0].max()+1.e-10).sum()))
            records.append(info)
            coeff = cells[dlc][0]
            bolt = np.array([[float(coeff[k]) for k in pair]
                             for pair in [('M04q', 'M04t'), ('otherQ', 'otherT')]])
            toe = np.array([float(coeff['toeQ']), float(coeff['toeT'])])
            histories.append((paired, mx / MREF, keep, beyond, bolt, toe))
    assert len(records) == 342
    return histories, records


def range_summary(records):
    summary = []
    for key in sorted(set(t['dlc'] for t in records)) + ['all']:
        group = [t for t in records if t['dlc'] == key or key == 'all']
        def col(k):
            return np.array([t[k] for t in group])
        info = dict(dlc=key, records=len(group), medianRangeRatio=np.median(col('rangeRatio')),
                    larger=int((col('rangeRatio') > 1.).sum()), medianResidualSDRatio=np.median(col('residualSDRatio')))
        for k in ('samples', 'outside', 'outsideQ', 'aboveQ', 'aboveWithinPool', 'abovePoolQ'):
            info[k] = int(col(k).sum())
        summary.append(info)
    return summary


def toe_floors(history, per_unit):
    x, mx, keep, _, _, toe = history
    y = x[keep] @ toe
    f = mx[keep] * abs(toe[0])
    if len(y) < 2:
        return {a: 0. for a in LEVELS}
    f = f - (f.max() + f.min()) / 2
    span_loss = np.ptp(f)/(2*per_unit)
    scale = 2*TOE_ERROR + span_loss + PADDING
    result = {}
    last = 0
    lower = np.inf
    for a in LEVELS:
        end = round(a*per_unit)
        assert end == a*per_unit
        for j in range(last, end):
            centre = (j + .5)/per_unit
            for sign in (-1., 1.):
                spans = half_cycles(y + (sign*centre)*f)
                t = np.maximum(0., spans-scale)/TW
                lower = min(lower, .5*LOW*minor(t).sum()*(1.-1.e-9))
        result[a] = lower
        last = end
    return result


def rank_cap(v, base, outside, beyond):
    ranges = half_cycles(v)
    n = len(v)-1
    c1 = min(beyond, n)
    c2 = min(outside, n)
    assert c1 <= c2
    u = 0.
    for lo, hi, shift in ((0, c1, 7.6), (c1, c2, 1.), (c2, n, 0.)):
        z = ranges[lo:hi]
        bias = 2*(base+shift)+PADDING
        u += major((z+bias)/BM).sum() + (hi-lo-len(z))*major(np.asarray(bias/BM))
    return .5*HIGH*u*(1.+1.e-9)


def bolt_caps(batch, scale):
    signals, errors, ranks = [], [], []
    for x, mx, keep, beyond, bolt, _ in batch:
        off = (~keep).astype(float) + 6.6*beyond
        outside = int((~keep).sum())
        extra = int(beyond.sum())
        for g, (q,t) in enumerate(bolt):
            base = BASE[g]
            for p,r in product((-1.,1.), repeat=2):
                v = q*x[:,0] + p*t*x[:,1] + r*(scale*q)*mx
                signals.append(v)
                errors.append(base+off+PADDING)
                ranks.append(rank_cap(v, base, outside, extra))
    timed = bound(np.column_stack(signals), np.column_stack(errors), 32)
    separate = np.asarray(ranks).reshape(len(batch),2,4).max(axis=2)
    temporal = timed.reshape(len(batch),2,4).max(axis=2)
    return separate, temporal


def allocate(u, lower, weights, groups, initial, later):
    assert np.all(weights > 0.) and np.all(lower >= 0.) and lower.max() > 0.
    ratios = np.array([assign(v, lower, weights, groups)[:2] for v in u])
    values = []
    for j, name in enumerate(('archived', 'permuted')):
        prior = ratios[:,j].max() + 1.e-12
        extra = []
        for row in u:
            excess = np.maximum(0., row - prior*lower)
            extra.append(sum(np.sort(weights[ids]) @ np.sort(excess[ids]) for ids in groups)
                         if j else weights @ excess)
        total = initial + max(later, prior)
        values.append(dict(allocation=name, M04=ratios[0,j], other=ratios[1,j], prior=prior,
                           complete=total, extra=max(extra), partial=total+max(extra)))
    return values


def limits(out):
    ref = [r for r in rows(out/'path_bounds.csv') if r['group']=='all' and float(r['errorMPa'])==.01]
    assert len(ref) == 28
    return max(float(r['firstHi']) for r in ref), max(float(r['post']) for r in ref)


def joint_limits(histories, records, out):
    weight = np.asarray([q['weight'] for q in records])
    cases = np.array([x['dlc'] for x in records])
    ids = [np.flatnonzero(cases==g) for g in sorted(set(cases))]
    initial, later = limits(out)
    prior = [r for r in rows(out/'record_caps.csv') if r['divisions']=='32' and r['scenario']=='extended']
    assert [r['member'] for r in prior] == [r['member'] for r in records]
    base = np.array([[float(r[k+'Upper']) for r in prior] for k in TAGS])
    toe = np.array([float(r['toeLo']) for r in prior])
    details, totals = [], []
    bins = defaultdict(list)
    for i,r in enumerate(records):
        bins[r['samples']].append(i)
    floors = {m: [toe_floors(y,m) for y in histories] for m in (16,32)}
    for a in (0.,) + LEVELS:
        signal = np.zeros((len(records),2))
        ordered = np.zeros_like(signal)
        if a:
            for group in bins.values():
                for j in range(0,len(group),24):
                    ix = group[j:j+24]
                    ordered[ix], signal[ix] = bolt_caps([histories[i] for i in ix],a)
        else:
            for i,k in enumerate(TAGS):
                ordered[:,i] = [float(r[k+'Rank']) for r in prior]
                signal[:,i] = [float(r[k+'Time']) for r in prior]
        u = np.minimum(ordered,signal).T
        if not a:
            assert np.array_equal(base, u)
        for m in ((16,32) if a else (0,)):
            lower = np.asarray([v[a] for v in floors[m]]) if a else toe
            for i,item in enumerate(records):
                d = dict(member=item['member'],dlc=item['dlc'],scale=a,cells=int(2*m*a),
                         weight=weight[i],toeLo=lower[i])
                for g,k in enumerate(TAGS):
                    d[k+'Rank'] = ordered[i,g]
                    d[k+'Time'] = signal[i,g]
                    d[k+'Upper'] = u[g,i]
                details.append(d)
            for stats in allocate(u,lower,weight,ids,initial,later):
                totals.append(dict(scale=a,cells=int(2*m*a),**stats))
    export(out/'bending_bounds.csv',details)
    export(out/'bending_totals.csv',totals)


def main(results, out):
    histories, rec = load_cases(results, out)
    export(out/'bending_records.csv',rec)
    export(out/'bending_components.csv',range_summary(rec))
    joint_limits(histories,rec,out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    main(args.results,args.out)
