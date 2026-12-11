from pathlib import Path
import argparse
import csv
import io
import math
import numpy as np


def table(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def read_probe(folder, run, start):
    keys = table(folder / (run + '_beam_keys.csv'))
    frames = table(folder / (run + '_frames.csv'))
    origins = [i for i, f in enumerate(frames)
               if f['step'] == start and float(f['time']) == 1.0]
    if len(origins) != 1:
        raise ValueError('Ambiguous probe origin in ' + run)
    probe = [origins[0]] + [i for i, f in enumerate(frames) if f['step'].startswith('TEST1_')]
    if probe != list(range(probe[0], probe[0] + 9)):
        raise ValueError('Expected nine consecutive probe states')
    legs = {'TEST1_04': (0., .25), 'TEST1_05': (.25, -.25), 'TEST1_06': (-.25, 0.)}
    q = [0.]
    for i in probe[1:]:
        a, b = legs[frames[i]['step']]
        q.append(a + (b - a) * float(frames[i]['time']))
    np.testing.assert_array_equal(q, [0., .125, .25, .125, 0., -.125, -.25, -.125, 0.])
    rows = [i for i, key in enumerate(keys) if key['bolt_id'].startswith('main_')]
    with np.load(folder / (run + '_fields.npz')) as data:
        beam = data['beam'][probe][:, rows].astype(np.float64)
    if beam.shape != (9, 240, 6) or not np.isfinite(beam).all():
        raise ValueError('Incomplete main bolt records')
    return [keys[i] for i in rows], np.array(q), beam


def resolve(beam, angles):
    radius = 21.653
    axial = beam[:, :, 0, None] / (math.pi * radius ** 2)
    bending = (beam[:, :, 3, None] * np.sin(angles)
               - beam[:, :, 4, None] * np.cos(angles)) / (math.pi * radius ** 3 / 4)
    return axial, bending, axial + bending


def render(folder):
    keys, q, held = read_probe(folder, 'kkAB', 'HIST_03')
    other, qr, tightened = read_probe(folder, 'kkRplus', 'LOCK')
    if other != keys or not np.array_equal(q, qr):
        raise ValueError('Misaligned section identifiers or probe loads')
    degrees = np.arange(-180., 180., 2.5)
    records = [resolve(beam, np.deg2rad(degrees)) for beam in (held, tightened)]
    h, r = [np.ptp(record[2], axis=0) for record in records]
    delta = r - h
    pair = [np.unravel_index(index, delta.shape) for index in (delta.argmin(), delta.argmax())]
    if pair[0][0] != pair[1][0] or abs(pair[0][1] - pair[1][1]) != 72:
        raise ValueError('Extremes do not occur at diametrically opposite fibres')
    out = io.StringIO(newline='')
    writer = csv.writer(out, lineterminator='\n')
    writer.writerow(['bolt_id', 'instance', 'element', 'integration_point', 'angle_deg',
                     'branch', 'q_at_minimum_stress', 'q_at_maximum_stress',
                     'axial_at_minimum_MPa', 'axial_at_maximum_MPa',
                     'bending_at_minimum_MPa', 'bending_at_maximum_MPa',
                     'axial_difference_MPa', 'signed_bending_difference_MPa',
                     'stress_range_MPa', 'range_change_from_held_MPa'])
    for i, j in pair:
        key = keys[i]
        for label, (axial, bending, total) in zip(['H', 'R+'], records):
            f = total[:, i, j]
            lo, hi = f.argmin(), f.argmax()
            ax = axial[[lo, hi], i, 0]
            be = bending[[lo, hi], i, j]
            da = ax[1] - ax[0]
            db = be[1] - be[0]
            if not np.isclose(da + db, np.ptp(f), rtol=0., atol=1e-12):
                raise ArithmeticError('Axial and bending components do not sum to the range')
            numbers = [q[lo], q[hi], *ax, *be, da, db, np.ptp(f), np.ptp(f) - h[i, j]]
            writer.writerow([key['bolt_id'], key['instance'], key['element'],
                             key['integration_point'], degrees[j], label,
                             *[format(value, '.17g') for value in numbers]])
    return out.getvalue().encode('utf-8')


def main():
    parser = argparse.ArgumentParser(description='Resolve opposite fibre ranges at the extreme changes in the main bolts.')
    parser.add_argument('--folder', type=Path, default=Path(__file__).resolve().parent / 'kk_pair')
    parser.add_argument('--verify-only', action='store_true')
    options = parser.parse_args()
    payload = render(options.folder)
    target = options.folder / 'opposite_fibres.csv'
    if options.verify_only:
        if target.read_bytes() != payload:
            raise ValueError('Opposite fibre results differ from the archived values')
    else:
        target.write_bytes(payload)


if __name__ == '__main__':
    main()

