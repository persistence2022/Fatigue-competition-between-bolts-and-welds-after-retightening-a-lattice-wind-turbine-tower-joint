from argparse import ArgumentParser
from pathlib import Path
import shutil
import subprocess
import sys
folder=Path(__file__).resolve().parent
cli=ArgumentParser(description='Reconstruct paired field responses and matched fatigue ledgers from the distributed data.')
group=cli.add_mutually_exclusive_group()
group.add_argument('--mechanics-only',action='store_true')
group.add_argument('--accounting-only',action='store_true')
cli.add_argument('--matlab-damage',action='store_true')
opts=cli.parse_args()
if not __debug__:raise RuntimeError('Enable assertions for this calculation.')
if opts.mechanics_only and opts.matlab_damage:cli.error('Select damage reconstruction or mechanical response only.')
def calculate(module,*flags):
    print('Running',module,*flags,flush=True)
    subprocess.run([sys.executable,'-B',str(folder/module),*flags],cwd=folder,check=True)
if not opts.accounting_only:
    for module in ['run_reduced.py','return_test.py','verify_return.py','mismatch.py']:
        calculate(module)
    calculate('pair_metrics.py','--smoke')
    calculate('pair_metrics.py')
    calculate('repeat_diagnostic.py')
    calculate('angular_extrema.py')
    calculate('restoration.py','--smoke')
    calculate('restoration.py')
    calculate('check_contact_equilibrium.py')
if not opts.mechanics_only:
    if opts.matlab_damage:
        matlab=shutil.which('matlab')
        if not matlab:raise FileNotFoundError('MATLAB required to regenerate the damage arrays.')
        subprocess.run([matlab,'-batch','damage_probe; damage_stream'],cwd=folder,check=True)
    calculate('damage_decision.py')
    calculate('damage_witness.py')
    calculate('damage_stream_decision.py')
print('Matched field and fatigue reconstruction completed.')
