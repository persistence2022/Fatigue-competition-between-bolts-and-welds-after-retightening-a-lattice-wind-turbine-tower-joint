import argparse
from pathlib import Path
import numpy as np
from timing import INPUT, LAWS, rows, export
from off_support import readings
from response import index
from paths import section_labels
from window_selection import load_records

DOSES = [(d/4, e) for e in (0., 6.6) for d in range(13)]
DOSES += [(1., float(e)) for e in range(1, 13)]
BASE = np.array([.75, .90])
TOE_ERROR = .60
SITE = 'DB2_short_B1/2'
PADDING = 1.e-8

def half_cycles(seq):
    values = seq[np.r_[True, np.diff(seq) != 0]]
    if len(values) < 2:
        return np.array([])
    changes = np.diff(values)
    values = values[np.r_[True, changes[1:]*changes[:-1] < 0, True]]
    stack, ranges = [], []
    for t in values:
        stack.append(t)
        while len(stack) >= 4:
            mid = abs(stack[-3] - stack[-2])
            if mid > min(abs(stack[-3]-stack[-4]), abs(stack[-2]-stack[-1])):
                break
            ranges.extend([mid, mid])
            del stack[-3:-1]
    ranges.extend(abs(np.diff(stack)))
    assert len(ranges) <= len(seq)-1
    assert np.isclose(sum(ranges), np.abs(np.diff(seq)).sum(), atol=2.e-10, rtol=2.e-11)
    return np.sort(ranges)[::-1]

def hull(points):
    pp = sorted(set(tuple(a) for a in points))
    def chain(xy):
        h = []
        for x, y in xy:
            while len(h) > 1:
                a, b = h[-2]
                p, q = h[-1]
                if (p-a)*(y-b) > (q-b)*(x-a):
                    break
                h.pop()
            h.append((x, y))
        return h[:-1]
    return np.array(chain(pp) + chain(reversed(pp)))

def support(xy, polygon):
    q, t = xy.T
    edges = np.roll(polygon, -1, axis=0) - polygon
    inside = np.logical_and.reduce([(q-p[0])*h[1] - (t-p[1])*h[0] <= 1.e-9
                                    for p, h in zip(polygon, edges)])
    outside_q = (q > polygon[:,0].max()+1.e-10) | (q < polygon[:,0].min()-1.e-10)
    assert np.all(~inside | ~outside_q)
    return inside, outside_q

def scale(law):
    rule = LAWS[law]
    assert rule['cutoff_MPa'] == 0 and rule['slopes'] == [3, 5]
    knee = rule['lower_range_MPa'][0]
    values = [knee**m / 10**a for m, a in zip([3,5], rule['log10A'])]
    return knee, min(values), max(values)

BM, _, HIGH = scale('main_W3')
TW, LOW, _ = scale('weld')

def major(t):
    return np.where(t <= 1., t**5, np.maximum(t**3, 5*t-4))

def minor(t):
    a = np.sqrt(108/125)
    return np.where(t < a, t**5, np.where(t < 1.2*a, a**4*(5*t-4*a), t**3))

def toe_bound(signal):
    if len(signal) < 2:
        return 0.
    r = half_cycles(signal)
    t = np.maximum(r - 2*TOE_ERROR - PADDING, 0.) / TW
    return .5*LOW*minor(t).sum()*(1.-1.e-9)

def prepare(sequence, n_out, n_q, base):
    r = half_cycles(sequence)
    n = len(sequence)-1
    j = min(n, n_out)
    k = min(n, n_q)
    blocks = []
    for left, right in [(0,k), (k,j), (j,n)]:
        nonzero = r[left:right]
        values = (nonzero + 2*base + PADDING)/BM
        blocks.append((values, right-left-len(nonzero), (2*base+PADDING)/BM))
    return blocks

def limits(batch, d, e):
    terms = []
    for values, zeros, shift in batch:
        t = np.array([(d+e)*2/BM, d*2/BM, 0.])[:,None]
        floor = major(shift+t)*zeros
        scores = np.array([np.bincount(a, weights=major(b+u), minlength=shift.shape[-1])
                           for (a,b), u in zip(values, t[:,0])])
        terms.append((scores+floor).sum(axis=0))
    y = np.array(terms)
    return .5*HIGH*np.maximum(y[0::2], y[1::2])*(1.+1.e-9)

def collect(columns):
    batch = []
    for group in columns:
        values, zeros, shifts = [], [], []
        for k in range(3):
            pieces = [z[k][0] for z in group]
            values.append((np.repeat(np.arange(len(pieces)), [len(p) for p in pieces]), np.concatenate(pieces)))
            zeros.append([z[k][1] for z in group])
            shifts.append([z[k][2] for z in group])
        batch.append((values, np.array(zeros), np.array(shifts)))
    return batch

def coefficients(results):
    ref = rows(results/'engineering/record_error.csv')
    r = {(z['dlc'], z['group']):z for z in ref if z['model']=='paired'}
    limits = {z['group']:float(z['combinedMPa']) for z in rows(results/'challenge/projection_errors.csv')
              if z['model']=='paired'}
    assert np.all(np.array([limits['04'], limits['other']]) < BASE) and limits['normal'] < TOE_ERROR
    knots = rows(results/'engineering/vertices.csv')
    keep = {dlc:readings(INPUT, knots, z['case']) for (dlc,g),z in r.items() if g=='04'}
    names = section_labels(INPUT,index(INPUT)[2])['DNV']
    idx = names.index(SITE)
    thickness = np.load(INPUT/'histories/W225.npz')['DNV_thickness'][idx]
    multiplier = max(1.,thickness/25.)**.2
    models = {}
    for dlc in keep:
        train = [v for tag,v in keep.items() if tag != dlc]
        x = np.vstack([a[i] for a,b,i in train])
        y = np.vstack([b[i].reshape(17,-1,3) for a,b,i in train])
        assert x.shape == (102,2) and y.shape == (102,2356,3)
        beta = np.linalg.lstsq(x, y.reshape(102,-1), rcond=None)[0].reshape(2,-1,3)
        toe = beta[:,960+idx,0]*multiplier
        slopes = []
        for name, indices in [('04',np.arange(30,40)),('other',np.r_[0:30,40:240])]:
            f, a, b = np.moveaxis(beta[:,indices],-1,0)
            radius = 21.653
            span = ((abs(f) + 4*np.hypot(a,b)/radius)/(np.pi*radius**2)).max(axis=1)
            saved = [float(r[dlc,name][key]) for key in ('slopeQ', 'slopeT_MNm')]
            assert np.allclose(span, saved, rtol=1.e-10, atol=1.e-10)
            slopes.append(span*(1.+1.e-10))
        models[dlc] = (toe, hull(x), slopes)
    return models

def inputs(results):
    meta, signals = load_records(INPUT/'loading/inputs')
    models = coefficients(results)
    records = []
    entries = [[],[],[],[]]
    for row, raw in zip(meta,signals):
        dlc = row['dlc']
        toe, polygon, slopes = models[dlc]
        x = raw[:,1:]/[-33700.,1000.]
        inside, beyond = support(x,polygon)
        n_out = int((~inside).sum())
        n_q = int(beyond.sum())
        weld = toe_bound(x[inside] @ toe)
        for g,scale in enumerate(slopes):
            q,t = (x*scale).T
            for j,signal in enumerate([q+t,q-t]):
                entries[2*g+j].append(prepare(signal,n_out,n_q,BASE[g]))
        records.append(dict(dlc=dlc,member=row['member'],weight=float(row['occurrence']),samples=len(x),
                            outsideHull=n_out,outsideBending=n_q,toeLo=weld))
    assert len(records) == 342
    return records, collect(entries), models

def aggregate(indices, weight, bounds, toe):
    w = weight[indices]
    a,b = bounds[:,indices]
    y = toe[indices]
    lower = w@y
    assert lower>0
    return dict(toeLo=lower,M04hi=w@a,otherHi=w@b,M04ratio=(w@a)/lower,otherRatio=(w@b)/lower,
                M04below=int(np.sum(a<y)),otherBelow=int(np.sum(b<y)),bothBelow=int(np.sum(np.maximum(a,b)<y)))

def main(results, out):
    out.mkdir(parents=True, exist_ok=True)
    records, batch, models = inputs(results)
    toe = np.array([r['toeLo'] for r in records])
    weights = np.array([r['weight'] for r in records])
    assert np.all(weights>0) and np.all(toe>=0)
    groups = {case:np.array([r['dlc']==case for r in records]) for case in models}
    groups['All'] = np.ones(len(records),dtype=bool)
    overall = []
    for d,e in DOSES:
        bounds = limits(batch,d,e)
        if (d,e) in ((0.,0.),(1.,6.6)):
            label = 'Base' if e==0 else 'Extra'
            for j,r in enumerate(records):
                r['M04'+label] = bounds[0,j]
                r['other'+label] = bounds[1,j]
        for key,idx in groups.items():
            info = dict(dlc=key,extraHullMPa=d,extraBendingMPa=e,records=int(idx.sum()))
            for name in ('samples','outsideHull','outsideBending'):
                info[name] = sum(r[name] for r,q in zip(records,idx) if q)
            info.update(aggregate(idx,weights,bounds,toe))
            overall.append(info)
    lower = weights@toe
    crossings = []
    for fixed,add,levels in [('bending',6.6,3.),('hull',1.,18.)]:
        for k,g in enumerate(['04','other']):
            def ratio(scale):
                d,e = (scale,add) if fixed=='bending' else (add,scale)
                return weights@limits(batch[2*k:2*k+2], d, e)[0]/lower
            low,high = 0.,levels
            assert ratio(low)<1 and ratio(high)>1
            while high-low>1.e-4:
                mid = (low+high)/2
                if ratio(mid)<1:
                    low = mid
                else:
                    high = mid
            crossings.append(dict(group=g,fixed=fixed,fixedMPa=add,extraLoMPa=low,extraHiMPa=high,
                                  ratioLo=ratio(low),ratioHi=ratio(high)))
    fitted = []
    for tag,(toe_beta,poly,slopes) in models.items():
        for i,(q,t) in enumerate(poly):
            fitted.append(dict(dlc=tag,vertex=i+1,q=q,torqueMNm=t,toeQ=toe_beta[0],toeT=toe_beta[1],
                               M04q=slopes[0][0],M04t=slopes[0][1],otherQ=slopes[1][0],otherT=slopes[1][1]))
    export(out/'support_points.csv',fitted)
    export(out/'support_records.csv',records)
    export(out/'support_bounds.csv',overall)
    export(out/'support_crossings.csv',crossings)

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    main(args.results, args.out)
