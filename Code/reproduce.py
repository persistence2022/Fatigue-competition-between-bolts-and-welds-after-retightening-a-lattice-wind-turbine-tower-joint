from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
base=Path(__file__).resolve().parent

def run(args,where=base):
    print('Running',Path(str(args[0])).name,*args[1:],flush=True)
    subprocess.run(args,cwd=where,check=True)

def py(file,*rest):
    run([sys.executable,'-B',str(base/file),*rest])

def matlab(section):
    exe=shutil.which('matlab')
    if not exe:raise RuntimeError('MATLAB must be on PATH')
    run([exe,'-batch',"run_fatigue_study('"+section+"')"])

def reference_inputs(permit_missing_damage=False):
    lines=(base/'SHA256.txt').read_text('utf-8-sig').splitlines()
    checked=0
    for line in lines:
        digest,subpath=line.split('  ',1)
        if permit_missing_damage and not (base/subpath).exists() and subpath.endswith(('_damage_f64.bin','_stream_f64.bin','/fig12_gain.csv')):
            continue
        with (base/subpath).open('rb') as f:
            assert hashlib.file_digest(f,'sha256').hexdigest()==digest,subpath
        checked+=1
    print('Validated',checked,'of',len(lines),'scientific fingerprints.',flush=True)

if __name__=='__main__':
    cli=argparse.ArgumentParser(description='Reconstruct and verify the fatigue competition results from local data.')
    cli.add_argument('--verify-only',action='store_true',help='Evaluate the supplied scientific results using independent implementations')
    cli.add_argument('--figures',action='store_true',help='Create the MATLAB quantitative figures after verification')
    args=cli.parse_args()
    if not __debug__:raise RuntimeError('Run with Python assertions enabled')
    reference_inputs(permit_missing_damage=not args.verify_only)
    if not args.verify_only:
        py('loading/rebuild_domain.py')
        py('intervention/reconstruct_probe_response.py','--mechanics-only')
        matlab('fields')
        py('intervention/reconstruct_probe_response.py','--accounting-only')
        matlab('decisions')
        reference_inputs()
    py('verification/check_input_tables.py')
    for f in ['direct','check_onset','check_sensors']:
        py('loading/crosscheck/'+f+'.py')
    py('competition/check_results.py','--audit-dir',str(base/'verification'))
    py('verification/check_competition.py')
    py('analysis/mechanism/verify_mechanism.py')
    py('analysis/target_selection/verify_selection.py')
    if args.figures:
        matlab('figures')
    print('Fatigue competition reproduction and numerical checks completed.')
