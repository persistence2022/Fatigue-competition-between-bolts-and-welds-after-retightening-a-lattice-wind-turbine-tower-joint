import argparse
from pathlib import Path
import numpy as np
from timing import INPUT, VIEWS, LAW, LAWS, COUNTS, ERR, MARGIN, rows, export, population, sequences
from continuation import rates
from range_enclosure import coefficients
from response import index
from paths import section_labels

EDGES = [0, .5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 45, 60]
EARLY, LATER = 44509, 44510

def values(samples, indices, centres, half):
    blocks = []
    for start in range(0, len(indices), 900):
        segment = slice(start, start + 900)
        blocks.append(rates(samples, None, LAWS['weld'], indices[segment],
                            centres[segment], half, ERR))
    rates_all = np.concatenate(blocks, axis=-1)
    p, b, u = rates_all[0], rates_all[1:3], rates_all[3:].reshape(2, 2, 2, -1)
    result = []
    for n in (EARLY, LATER):
        d = 1 - n*p - b
        assert np.all(d > 0)
        with np.errstate(divide='ignore'):
            life = 1 + d / u
        assert np.all(life[:, :, 0] >= life[:, :, 1])
        result.append(np.stack([life[:, :, 1] * (1 - MARGIN), life[:, :, 0] * (1 + MARGIN)], axis=2))
    return np.stack(result)

def ring(samples, start, end):
    bands = max(1, int(np.ceil((end - start)/2.5)))
    half = (end - start)/(2 * bands)
    cells = start + (1 + np.arange(bands)*2)*half
    if half:
        cells = np.r_[-cells[::-1], cells]
    sites = np.repeat(np.arange(1396), len(cells))
    angles = np.tile(cells, 1396)
    lo = np.zeros((2, 2, 2))
    hi = np.full(lo.shape, np.inf)
    for level in range(10 if half else 1):
        t = values(samples, sites, angles, half)
        lower = t[:, :, :, 0]
        upper = t[:, :, :, 1]
        lo = np.maximum(lo, lower.min(axis=-1))
        hi = np.minimum(hi, upper.min(axis=-1))
        assert np.all((lo > 1) & (lo <= hi))
        if level == 9 or not half:
            break
        keep = (lower <= hi[..., None]).any(axis=(0, 1, 2))
        assert keep.any()
        half *= .5
        sites = np.repeat(sites[keep], 2)
        angles = (angles[keep, None] + np.array([-half, half])).ravel()
    return lo, hi

def sector_table(samples, bands, populations):
    output = []
    lo = hi = np.inf
    for j, width in enumerate(EDGES):
        x, y = ring(samples, EDGES[max(0,j-1)], width)
        lo = np.minimum(lo, x)
        hi = np.minimum(hi, y)
        for t, n in enumerate([EARLY, LATER]):
            for c, count in enumerate(COUNTS):
                r = bands[n, count]
                record = dict(case='D2', n=n, count=count, halfWidthDeg=width, errorMPa=ERR)
                for i, arm in enumerate('HR'):
                    other = min(populations[count, group, arm, 44520.][0] for group in ('other', 'side'))
                    guard = other * (1 - MARGIN)
                    tl, th = [float(r[arm+'target'+key]) for key in ('Lo','Hi')]
                    wl, wh = lo[t, c, i], hi[t, c, i]
                    assert guard > min(th, wh)
                    g = 'M04' if th < wl else ('weld' if wh < tl else 'M04 weld')
                    record.update({arm+'lo': min(tl, wl), arm+'hi': min(th, wh), arm+'weldLo': wl,
                                   arm+'weldHi': wh, arm+'targetLo': tl, arm+'targetHi': th,
                                   arm+'otherLo': guard, arm+'candidates': g})
                record['RHlo'] = record['Rlo'] / record['Hhi']
                record['RHhi'] = record['Rhi'] / record['Hlo']
                record['gainToFibre'] = record['Rlo'] / float(r['HatFibreHi'])
                if width <= 3:
                    assert record['Hcandidates'] == 'M04'
                    assert record['gainToFibre'] > (1.10 if width <= .5 else 1.)
                output.append(record)
    return output

def wider(samples, names, bands, populations):
    sites0 = np.array([names.index('TC1-18/1'), names.index('TC1-18/0'), names.index('TC1-18/0')])
    angles0 = np.array([-5., -8., -21.75])
    upper = values(samples, sites0, angles0, 0.)[0, :, 0, 1]
    targets = [(5., EARLY), (8., LATER)]
    non_weld = np.zeros((2, 2))
    for j, (width, n) in enumerate(targets):
        for c, count in enumerate(COUNTS):
            limit = min(populations[count, group, 'H', 44520.][0] for group in ('other','side'))
            non_weld[j,c] = min(limit * (1 - MARGIN), float(bands[n, count]['HtargetLo']))
            assert non_weld[j,c] > upper[c,j]
    half = 1.25
    z = np.arange(-60 + half, 60, 2 * half)
    sites = np.repeat(np.arange(len(names)), len(z))
    angles = np.tile(z, len(names))
    worst = np.zeros((2, 2))
    possible = [[set(),set()] for _ in targets]
    for step in range(14):
        v = values(samples, sites, angles, half)
        keep = np.zeros(len(sites), dtype=bool)
        for j, (width, n) in enumerate(targets):
            admissible = np.maximum(width, np.abs(angles)-half)
            for c in range(2):
                cap = np.minimum.reduce([np.where(admissible >= abs(a), u, np.inf)
                                         for a,u in zip(angles0, upper[c])])
                held = v[j,c,0,0]
                live = held <= cap
                ratio = v[0,c,1,1] / held
                done = live & (ratio < .9999)
                worst[j,c] = max(worst[j,c], ratio[done].max(initial=0.))
                possible[j][c].update(sites[done].tolist())
                keep |= live & ~done
        if not keep.any():
            break
        half *= .5
        sites = np.repeat(sites[keep], 2)
        angles = (angles[keep, None] + np.array([-half, half])).ravel()
    assert not keep.any() and np.all((worst > 0) & (worst < 1))
    return [dict(case='D2', nStart=EARLY, nEnd=n, count=COUNTS[c], errorMPa=ERR, minDeg=width,
                 maxDeg=60., boltLifeLo=non_weld[j,c], weldUpper5=upper[c,0], weldUpper8=upper[c,1],
                 weldUpper2175=upper[c,2], RHhi=worst[j,c],
                 possibleStations=' '.join(names[s] for s in sorted(possible[j][c])))
            for j, (width,n) in enumerate(targets) for c in range(2)]

def main(results, timing, out):
    prior = dict(np.load(INPUT/'histories/W225.npz'))
    names = section_labels(INPUT, index(INPUT)[2])['DNV']
    samples = [coefficients(d['DNV'], 'DNV', prior['DNV_thickness']) for d in [prior]+sequences(INPUT,'D2')]
    pop = population(rows(results/'engineering/continuation_groups_large.csv'), 'D2')
    bands = {(int(r['n']), r['count']): r for r in rows(timing/'timing.csv') if
             r['case']=='D2' and r['view']=='normal' and int(r['n']) in (EARLY,LATER)}
    assert len(bands) == 4
    out.mkdir(exist_ok=True, parents=True)
    limits = sector_table(samples, bands, pop)
    broad = wider(samples, names, bands, pop)
    export(out/'weld_directions.csv', limits)
    export(out/'weld_intervals.csv', broad)

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    for name in ('results','timing','out'):
        parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args()
    main(args.results, args.timing, args.out)
