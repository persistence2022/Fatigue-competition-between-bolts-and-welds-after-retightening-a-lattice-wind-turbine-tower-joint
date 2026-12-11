from pathlib import Path
from data_files import ROOT, collect, prepare, sha256
import argparse
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description='Rebuild the joint analysis or verify the archived results in a fresh directory.')
    parser.add_argument('--work', type=Path, default=ROOT.parent / 'Study_run', help='A new directory outside the archive')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--verify-only', action='store_true', help='Check the archived results independently in Python')
    mode.add_argument('--prepare-only', action='store_true', help='Restore the complete analysis tree without running the analysis')
    parser.add_argument('--figures', action='store_true', help='Regenerate the supplementary figures in MATLAB')
    parser.add_argument('--tables', action='store_true', help='Regenerate the numerical display tables')
    options = parser.parse_args()
    if not __debug__:
        parser.error('Use Python with assertions enabled')
    if options.prepare_only and (options.tables or options.figures):
        parser.error('Select calculation or preparation')
    if options.work.exists() or options.work.resolve().is_relative_to(ROOT):
        parser.error('Choose a new directory outside the archive')
    records = collect()
    work = prepare(options.work, records, options.verify_only or options.prepare_only)
    print('Working directory', work, flush=True)
    if options.prepare_only:
        return
    args = [sys.executable, '-B', str(work / 'calculate.py')]
    for name in ('verify_only', 'figures', 'tables'):
        if getattr(options, name):
            args.append('--' + name.replace('_', '-'))
    subprocess.run(args, cwd=work, check=True)
    same = {'Inputs': 0, 'Derived': 0}
    for key, (group, source, digest) in records.items():
        if group == 'Derived' and key.parts[0] == 'tables' and not (options.tables or options.verify_only):
            continue
        if key.as_posix() == 'loading/FigS01_peak_quartiles.csv' and not (options.figures or options.verify_only):
            continue
        target = work / key
        if not target.is_file() or sha256(target) != digest:
            raise ValueError(f'Output differs from the archive at {key}')
        same[group] += 1
    print('Files matching catalogue hashes', same, flush=True)


if __name__ == '__main__':
    main()

