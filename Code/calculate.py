import argparse
import filecmp
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
WRITING = ROOT / 'analysis' / 'writing'
WRITING_RESULTS = (
    'Table_S1.csv', 'Exposure_windows.csv', 'Exposure_windows.json',
    'Exposure_inputs_sha256.json', 'Distinct_field_candidate_bounds.csv',
    'Registration_strata.csv', 'Candidate_verification.json',
    'Net_windows.csv', 'Net_horizons.csv', 'Common_bounds.csv', 'Common_segments.csv',
)

def execute(script, *options):
    subprocess.run([sys.executable, '-B', str(script), *map(str, options)],
                   cwd=ROOT, check=True)

def main():
    parser = argparse.ArgumentParser(description='Reconstruct and verify the registered-point analysis and manuscript results.')
    parser.add_argument('--verify-only', action='store_true',
                        help='Check the delivered results, including fresh evaluations of the derived tables.')
    parser.add_argument('--figures', action='store_true',
                        help='Also redraw the ten supplementary figures in MATLAB.')
    parser.add_argument('--tables', action='store_true',
                        help='Generate the six numerical display tables after verification.')
    options = parser.parse_args()
    if not __debug__:
        parser.error('Use Python with assertions enabled.')
    flags = ['--verify-only'] if options.verify_only else []
    execute(ROOT / 'reproduce.py', *flags)
    execute(ROOT / 'intervention' / 'opposite_fibres.py', *flags)
    with tempfile.TemporaryDirectory(prefix='writing_', dir=WRITING) as scratch_name:
        scratch = Path(scratch_name)
        execute(WRITING / 'matched_horizons.py', ROOT, scratch)
        execute(WRITING / 'net_horizons.py', ROOT, scratch)
        execute(WRITING / 'common_bounds.py', ROOT, scratch)
        execute(WRITING / 'run_supplement.py', '--inputs', ROOT, '--output', scratch)
        assert {p.name for p in scratch.iterdir()} == set(WRITING_RESULTS)
        if options.verify_only:
            for name in WRITING_RESULTS:
                if not filecmp.cmp(scratch / name, WRITING / name, shallow=False):
                    raise ValueError(f'Recalculated derived result differs for {name}')
        else:
            for name in WRITING_RESULTS:
                (scratch / name).replace(WRITING / name)

    execute(ROOT / 'verification' / 'check_readings.py')
    if options.tables:
        execute(ROOT / 'make_tables.py')
    if options.figures:
        from reproduce import matlab
        matlab('figures')
    print('Calculation and derived table checks completed.', flush=True)

if __name__ == '__main__':
    main()
