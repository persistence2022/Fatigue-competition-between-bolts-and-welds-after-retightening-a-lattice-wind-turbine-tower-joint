from fractions import Fraction
from pathlib import Path
from itertools import combinations
import math
import sys
import numpy as np
from net_horizons import Horizon, read_case, read, exact, emit

class Branch(Horizon):
    def __init__(self, prior_end, prior, debit, rate, count):
        assert np.isfinite(rate).all() and np.min(rate) >= 0 and np.max(rate) > 0
        self.count = count
        super().__init__(prior_end, prior, debit, rate)

    def line(self, i):
        if i not in self.lines:
            rate = exact(self.u[i])
            self.lines[i] = (self.count + (1 - exact(self.d[i])) / rate, -exact(self.p[i]) / rate)
        return self.lines[i]

    def winner(self, n):
        spare = 1 - self.d - float(n) * self.p
        times = np.divide(spare, self.u, out=np.full_like(self.u, np.inf), where=self.u > 0)
        i = int(times.argmin())
        candidate = self.value(i, n)
        assert candidate >= self.count
        delta = spare - float(candidate - self.count) * self.u
        near = np.flatnonzero((self.u > 0) & (delta <= 1e-12))
        assert i in near
        return min((self.value(int(v), n), int(v)) for v in near)[1]

    def at(self, n):
        return self.value(self.active(n), n)

    def check_segment(self, lo, hi, index):
        for x in (lo,hi):
            time = self.value(index,x)
            assert time >= self.count
            due = float(time - self.count) * self.u
            margin = 1 - self.d - float(x) * self.p - due
            require = np.flatnonzero((self.u > 0) & (margin <= 1e-12))
            assert index in require
            assert all(self.value(int(j),x) >= time for j in require)


def branches(root, grade, direction, mode):
    p, fresh, hold, retightened, _, first, names = read_case(root, grade, direction)
    stop = 1 / exact(p.max())
    if mode == 'finite':
        bh, uh, br, ur, m = hold, hold, first, retightened, 1
    else:
        folder = root / 'intervention/kk_pair/sn'
        profiles = ('main_' + grade, 'side_' + grade, 'weld_DNV_' + direction)
        v = np.vstack([read(folder / (c + '_stream_f64.bin'), 7) for c in profiles])
        assert np.array_equal(hold, v[:, 4]) and np.array_equal(first, v[:, 0])
        bh, uh, br, ur, m = v[:, 5], v[:, 5] - v[:, 4], v[:, 1], v[:, 2] - v[:, 1], 2
    return dict(H=Branch(stop,p,bh,uh,m), R=Branch(stop,p,br,ur,m),
                V=Branch(stop,fresh,bh,uh,m), C=Branch(stop,fresh,br,ur,m)), names

def common(arms, reference, names):
    use = {a:arms[a] for a in 'C' + reference}
    stop = min(h.end for h in use.values())
    anchors = {Fraction(0), stop}
    anchors.update(b for h in use.values() for a,b,i in h.spans if b < stop)
    base = sorted(anchors)
    for lo,hi in zip(base,base[1:]):
        mid = (lo + hi) / 2
        for r,s in combinations(reference,2):
            a,b = arms[r],arms[s]
            slope1 = a.line(a.active(mid))
            slope2 = b.line(b.active(mid))
            if slope1[1] != slope2[1]:
                n = (slope1[0] - slope2[0]) / (slope2[1] - slope1[1])
                if lo < n < hi:
                    anchors.add(n)
    grid = sorted(anchors)
    def point(n):
        val = {r: arms[r].at(n) for r in reference}
        den = max(val,key=val.get)
        ratio = arms['C'].at(n) / val[den]
        return ratio,den
    best = max(grid,key=lambda n:point(n)[0])
    ratio,arm = point(best)
    integers = {k for n in grid for k in (math.floor(n),math.ceil(n),math.ceil(n)-1) if 0 <= k < stop}
    by_block = max(sorted(integers),key=lambda n:point(n)[0])
    segments = []
    for left,right in zip(grid,grid[1:]):
        n = (left + right) / 2
        mid,ref = point(n)
        for h in use.values():
            h.check_segment(left,right,h.active(n))
        assert all(arms[ref].at(x) >= arms[a].at(x) for a in reference for x in (left,right))
        lo,hi = point(left)[0],point(right)[0]
        assert min(lo,hi) <= mid <= max(lo,hi)
        segments.append(dict(start=float(left),end=float(right),reference=ref,
                             combined_point=names[arms['C'].active(n)],
                             reference_point=names[arms[ref].active(n)],
                             ratio_at_start=float(lo),ratio_at_end=float(hi)))
    return dict(common_end_exclusive=float(stop),segments=len(segments),
                ratio_supremum=float(ratio),gain_supremum_percent=float(100*(ratio-1)),
                attained=best < stop,bound_exposure=float(best),binding_reference=arm,
                integer_max_ratio=float(point(by_block)[0]),integer_gain_percent=float(100*(point(by_block)[0]-1)),
                first_best_integer=by_block,
                above_ten_percent=ratio>Fraction(11,10)),segments

def cases_test():
    end = Fraction(4)
    def artificial(constant, slope):
        return Branch(end, np.array([-slope / 8,.015625]), np.array([1. - (constant - 1.) / 8,0.]), np.array([.125,.015625]), 1)
    ex = dict(C=artificial(6,0), H=artificial(5,0), R=artificial(7,-1))
    test, pieces = common(ex, 'HR', ['example'])
    assert test['ratio_supremum'] == 1.2 and test['attained'] and test['bound_exposure'] == 2
    assert len(pieces) == 2 and test['first_best_integer'] == 2
    ex = dict(C=artificial(6,0), H=artificial(8,-1), R=artificial(7,-1))
    test, pieces = common(ex, 'HR', ['example'])
    assert not test['attained'] and test['ratio_supremum'] == 1.5
    assert test['integer_max_ratio'] == 1.2

def run(root, dest):
    cases_test()

    results,parts = [],[]
    for grade in ('W3','F1','EC3'):
        for direction in ('normal','sector'):
            for mode in ('finite','replay'):
                arms, names = branches(root,grade,direction,mode)
                for reference in ('V','HR','HRV'):
                    common_fields = dict(bolt=grade,weld='DNV_'+direction,counting=mode,reference_set=reference)
                    bound,spans = common(arms,reference,names)
                    results.append({**common_fields,**bound})
                    parts.extend({**common_fields,**s} for s in spans)
                assert results[-1]['common_end_exclusive']==results[-2]['common_end_exclusive']
                assert results[-1]['ratio_supremum']<=results[-2]['ratio_supremum']
    assert len(results)==36
    emit(dest / 'Common_bounds.csv',results)
    emit(dest / 'Common_segments.csv',parts)

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with Python assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]))
