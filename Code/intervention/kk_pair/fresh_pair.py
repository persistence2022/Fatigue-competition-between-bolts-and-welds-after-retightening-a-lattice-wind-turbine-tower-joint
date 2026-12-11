from pathlib import Path
import sys,shutil,subprocess,re,json,hashlib,gzip,argparse
p=Path(__file__).resolve().parent
cli=argparse.ArgumentParser()
cli.add_argument('work',type=Path);cli.add_argument('--solve',action='store_true')
cli.add_argument('--cpus',default=8,type=int);cli.add_argument('--gpus',default=1,type=int)
cli.add_argument('--restoration',action='store_true',help='Include the coordinated six-bolt restoration branch')
args=cli.parse_args()
dest=args.work.resolve()
assert dest!=p and not dest.exists(), 'Choose an unused work folder.'
raw=gzip.decompress((p/'parent225.inp.gz').read_bytes())
assert hashlib.sha256(raw).hexdigest()==json.loads((p/'parent_deck.json').read_text('utf8'))['parent_sha256']
dest.mkdir(parents=True)
(dest/'parent225.inp').write_bytes(raw)
branch_names=['kkAB','kkBA']+(['kkRplus'] if args.restoration else [])
for j in branch_names:
    shutil.copyfile(p/(j+'.inp'),dest/(j+'.inp'))
if not args.solve:print('Prepared only',dest);sys.exit(0)
abq=shutil.which('abaqus');assert abq
assert shutil.disk_usage(dest).free>120e9
for job in ['parent225']+branch_names:
    command=[abq,'job='+job,'input='+job+'.inp','cpus='+str(args.cpus),'threads_per_mpi_process='+str(args.cpus),'memory=32000mb','interactive']
    if args.gpus:command.append('gpus='+str(args.gpus))
    if job=='kkRplus':
        prior=(dest/'kkAB.sta').read_text(errors='ignore')
        aa=[s.split() for s in prior.splitlines() if re.match(r'^\s*7\s+\d+\s+',s)]
        assert aa[-1][1]=='4' and abs(float(aa[-1][7])-1)<1e-8, 'Recheck the held return state.'
        command.append('oldjob=kkAB')
    elif job!='parent225':command.append('oldjob=parent225')
    with (dest/(job+'.log')).open('w') as stream:subprocess.run(command,cwd=dest,stdout=stream,stderr=subprocess.STDOUT,check=True)
    status=(dest/(job+'.sta')).read_text(errors='ignore')
    assert 'THE ANALYSIS HAS COMPLETED SUCCESSFULLY' in status
    if job=='parent225':
        rows=[s.split() for s in status.splitlines() if re.match(r'^\s*4\s+\d+\s+',s)]
        assert rows[-1][1]=='11' and abs(float(rows[-1][7])-1)<1e-8, 'Recheck the Step-4 terminal increment before proceeding.'
