from fractions import Fraction
from pathlib import Path
import argparse
import csv
import gzip
import json
import math

import numpy as np

TAU = Fraction(11, 10)
AGES = (43500, 44000, *range(44526, 44533))


def exact(value):
    return Fraction.from_float(float(value))


def read(path, columns):
    a = np.fromfile(path, dtype='<f8').reshape((-1, columns), order='F')
    assert np.all(np.isfinite(a)) and np.all(a >= 0)
    return a


def read_case(root, bolt, toe):
    source = root / 'competition/data'
    local = root / 'intervention/kk_pair/sn'
    chunks, keys = [], []
    for channel in ('main_' + bolt, 'side_' + bolt, 'weld_DNV_' + toe):
        prior = read(source / (channel + '.bin'), 7)[:, 2]
        probe = read(local / (channel + '_damage_f64.bin'), 5)
        with gzip.open(source / (channel + '.keys.gz'), 'rt', encoding='utf8') as f:
            labels = [s.strip() for s in f]
        assert len(prior) == len(probe) == len(labels)
        chunks.append(np.column_stack((prior, probe[:, :4])))
        keys.extend(labels)
    mask = np.fromiter((json.loads(v)[0] == 'main_04' for v in keys), dtype=bool)
    assert mask.sum() == 1440 and len(keys) == 34560 + 103680 + (1396 if toe == 'normal' else 68404)
    p, hold, adjust, operation, first = np.vstack(chunks).T
    assert np.max(first) < 1 and np.max(hold) < 1
    return p, np.where(mask, 0., p), hold, adjust, operation, first, keys


def limit(p, debit):
    pos = p > 0
    time = np.divide(1 - debit, p, out=np.full_like(p, np.inf), where=pos)
    least = time.min()
    hits = np.flatnonzero(pos & (time <= least * (1 + 1e-12)))
    return min((1 - exact(debit[i])) / exact(p[i]) for i in hits)


class Horizon:
    def __init__(self, prior_end, p, d, u):
        self.p, self.d, self.u = p, d, u
        self.end = min(prior_end, limit(p, d))
        self.lines = {}
        self.spans = self.cut(Fraction(0), self.end, self.winner(0), self.winner(self.end))

    def line(self, i):
        if i not in self.lines:
            rate = exact(self.u[i])
            self.lines[i] = (1 + (1 - exact(self.d[i])) / rate, -exact(self.p[i]) / rate)
        return self.lines[i]

    def value(self, i, n):
        a, b = self.line(i)
        return a + b * n

    def winner(self, n):
        p, d, u = self.p, self.d, self.u
        spare = 1 - d - float(n) * p
        t = np.divide(spare, u, out=np.full_like(u, np.inf), where=u > 0)
        i = int(t.argmin())
        for _ in range(16):
            v = self.value(i, n)
            assert v >= 1
            gap = spare - float(v - 1) * u
            near = np.flatnonzero((u > 0) & (gap <= 1e-12))
            assert i in near
            best, j = min((self.value(int(k), n), int(k)) for k in near)
            if best == v:
                return i
            assert best < v
            i = j
        raise ArithmeticError('The active point could not be certified.')

    def cut(self, lo, hi, i, j):
        if i == j:
            return [(lo, hi, i)]
        a, b = self.line(i)
        c, d = self.line(j)
        if b == d:
            assert a == c
            return [(lo, hi, i)]
        x = (c - a) / (b - d)
        assert lo <= x <= hi
        if x == lo:
            return [(lo, hi, j)]
        if x == hi:
            return [(lo, hi, i)]
        k = self.winner(x)
        if self.value(k, x) == self.value(i, x):
            return [(lo, x, i), (x, hi, j)]
        return self.cut(lo, x, i, k) + self.cut(x, hi, k, j)

    def active(self, n):
        return next(i for a, b, i in self.spans if a <= n <= b)


def compare(num, den):
    stop = min(num.end, den.end)
    knots = sorted({Fraction(0), stop} | {b for h in [num, den] for a, b, i in h.spans if b < stop})
    windows = []
    for left, right in zip(knots, knots[1:]):
        x = (left + right) / 2
        i, j = num.active(x), den.active(x)
        v = num.value(i, left) - TAU * den.value(j, left)
        w = num.value(i, right) - TAU * den.value(j, right)
        if v <= 0 and w <= 0:
            continue
        assert left > 0 or v <= 0
        a = left if v >= 0 else left + v * (right - left) / (v - w)
        b = right if w >= 0 else left + v * (right - left) / (v - w)
        assert a < b
        if windows and windows[-1][1] == a and v > 0:
            windows[-1] = (windows[-1][0], b)
        else:
            windows.append((a, b))
    return stop, windows


def ratio(top, bottom):
    return float(top / bottom) if top is not None and bottom is not None else ''


def emit(path, rows):
    with path.open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def run(root, dest):
    times, bounds = [], []
    for curve in ('W3', 'F1', 'EC3'):
        for toe in ('normal', 'sector'):
            p, cleared, hold, adjust, operation, first, keys = read_case(root, curve, toe)
            prior_end = 1 / exact(p.max())
            op_end = min(prior_end, limit(p, operation))
            arms = {
                'held': Horizon(prior_end, p, hold, hold),
                'adjusted': Horizon(prior_end, p, first, adjust),
                'adjusted_clear': Horizon(prior_end, cleared, first, adjust),
                'held_clear': Horizon(prior_end, cleared, hold, hold),
            }
            comparisons = [
                ('adjusted_over_held', 'adjusted', 'held'),
                ('clear_over_adjusted', 'adjusted_clear', 'adjusted'),
                ('adjusted_clear_over_held', 'adjusted_clear', 'held'),
                ('held_clear_over_held', 'held_clear', 'held'),
                ('adjusted_clear_over_held_clear', 'adjusted_clear', 'held_clear'),
            ]
            common = dict(resistance=curve, weld='DNV_' + toe)
            for name, x, y in comparisons:
                stop, intervals = compare(arms[x], arms[y])
                assert len(intervals) <= 1
                a, b = intervals[0] if intervals else (None, None)
                mid = (a + b) / 2 if intervals else None
                bounds.append(dict(**common, comparison=name, threshold=float(TAU),
                                   prior_end_exclusive=float(prior_end),
                                   adjustment_alone_end_exclusive=float(op_end),
                                   paired_end_exclusive=float(stop),
                                   start_exclusive=float(a) if intervals else '',
                                   end_exclusive=float(b) if intervals else '',
                                   width=float(b - a) if intervals else 0.,
                                   integer_count=math.ceil(b) - math.floor(a) - 1 if intervals else 0,
                                   numerator_midpoint_key=keys[arms[x].active(mid)] if intervals else '',
                                   denominator_midpoint_key=keys[arms[y].active(mid)] if intervals else ''))
            for n in AGES:
                rec = dict(**common, prior_blocks=n, maximum_prior_damage=float(n / prior_end))
                val = {}
                for name, h in arms.items():
                    valid = n < h.end
                    i = h.active(n) if valid else None
                    v = h.value(i, n) if valid else None
                    rec[name] = float(v) if valid else ''
                    rec[name + '_status'] = 'survives' if valid else ('prior_crossing' if n >= prior_end else 'prefix_crossing')
                    rec[name + '_key'] = keys[i] if valid else ''
                    val[name] = v
                rec.update({name: ratio(val[x], val[y]) for name, x, y in comparisons})
                times.append(rec)
    assert len(times) == 54 and len(bounds) == 30
    dest.mkdir(exist_ok=True, parents=True)
    emit(dest / 'Net_horizons.csv', times)
    emit(dest / 'Net_windows.csv', bounds)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Compare the four matched finite-probe histories on their respective survival domains.')
    parser.add_argument('package', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    run(args.package.resolve(), args.output.resolve())
