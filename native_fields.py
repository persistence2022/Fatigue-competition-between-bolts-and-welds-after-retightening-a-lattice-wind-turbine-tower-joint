from pathlib import Path
import argparse, os, sys, subprocess, shutil, re
import numpy as np

sys.dont_write_bytecode=True
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'Code/models'))
from response import convert, rows

def localpath(p):
    p=p.resolve()
    if os.name=='nt':
        s=os.fspath(p)
        if s.startswith('\\\\?\\')and len(s)>6 and s[5]==':':
            p=Path(s[4:])
        if str(p).startswith('\\\\'):
            raise ValueError('Use a short local solver path on a drive with a letter.')
    return p

def compare(source,tag,folder):
    e=folder/(tag+'.npz')
    with np.load(e) as a,np.load(source/'response'/e.name) as b:
        if set(a.files)!=set(b.files):raise ValueError('Output channels changed')
        if not np.array_equal(a['step'],b['step']) or not np.array_equal(a['increment'],b['increment']) or not np.allclose(a['time'],b['time'],rtol=0.,atol=1.e-10):raise ValueError('The increment sequence changed. Check cutbacks and restart indices.')
        if not np.array_equal(a['variables'],b['variables']):raise ValueError('Energy channels changed')
        for key in a.files:
            if a[key].dtype.kind=='f':
                if a[key].shape!=b[key].shape:raise ValueError('Field dimensions changed')
                err=np.abs(a[key]-b[key])
                ref=np.maximum(1.,np.abs(b[key]))
                print(tag,key,'max abs',float(np.max(err)),'max scaled',float(np.max(err/ref)))

def main():
    parser=argparse.ArgumentParser(description='List the model sequence, solve one input deck or extract saved results.')
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--job')
    parser.add_argument('--task',choices=['plan','solve','extract','compare'],default='plan')
    parser.add_argument('--cpus',type=int,default=8)
    parser.add_argument('--gpus',type=int,choices=[0,1],default=1)
    parser.add_argument('--memory',type=int,default=12000,help='Solver memory in MB')
    parser.add_argument('--database',type=Path,help='Optional directory containing existing output databases for extraction')
    options=parser.parse_args()
    if not __debug__:parser.error('Use Python without -O.')
    if options.cpus<1 or options.memory<1:parser.error('Use positive processor and memory settings.')
    workspace=localpath(options.work)
    if workspace.is_relative_to(localpath(root)) or localpath(root).is_relative_to(workspace):parser.error('Use a separate workspace.')
    jobs=workspace/'models'
    graph={'p225':''}
    for row in rows(jobs/'models.csv'):graph[row['job']]=row['oldjob']
    for row in rows(jobs/'basis_jobs.csv'):graph[row['job']]=row['oldjob']
    graph.update(coupledH='',coupledR='coupledH',coupledPrior='coupledH',coupledD2H='coupledH',coupledD2R='coupledR',slipH='',slipR='slipH',slipD2H='slipH',slipD2R='slipR')
    for job,parent in graph.items():
        if parent and parent not in graph:raise ValueError('Parent missing')
        if not (jobs/(job+'.inp')).is_file():raise FileNotFoundError(job)
        if options.task=='plan':print(job,'from',parent or 'initial assembly')
    if options.task=='plan':return
    job=options.job
    if job not in graph:parser.error('Select one of the listed job names.')
    old=graph[job]
    solver=os.environ.get('ABAQUS_COMMAND') or shutil.which('abaqus')
    if not solver and options.task!='compare':raise FileNotFoundError('Set ABAQUS_COMMAND to the solver launcher.')
    def completed(k):
        f=jobs/(k+'.sta')
        return f.exists() and 'COMPLETED SUCCESSFULLY' in f.read_text(errors='replace')
    if options.task=='solve':
        if options.database:parser.error('Use --database only for extraction.')
        if any((jobs/(job+ext)).exists() for ext in ('.odb','.sta','.res','.lck')):raise FileExistsError('Output exists. Inspect this job or use a fresh calculation directory.')
        if old:
            if not completed(old) or not (jobs/(old+'.res')).is_file():raise RuntimeError('Solve '+old+' first.')
            line=re.search(r'(?im)^\*Restart,\s*read,\s*step=(\d+),\s*inc=(\d+)',(jobs/(job+'.inp')).read_text('ascii'))
            if not line:raise RuntimeError('Check the restart definition.')
            states=[]
            for i in (jobs/(old+'.sta')).read_text(errors='replace').splitlines():
                r=i.split()
                if len(r)>=9 and r[0]==line[1] and r[1].isdecimal() and r[2].isdecimal():states.append(r)
            if not states or int(states[-1][1])!=int(line[2]) or abs(float(states[-1][7])-1.)>1.e-8:raise RuntimeError('Check the terminal increment at the requested restart step.')
        cmd=[solver,'job='+job,'input='+job+'.inp','cpus='+str(options.cpus),'threads_per_mpi_process='+str(options.cpus),'memory='+str(options.memory)+'mb','output_precision=full','interactive']
        if old:cmd.insert(3,'oldjob='+old)
        if options.gpus:cmd.insert(3,'gpus=1')
        subprocess.run(cmd,cwd=jobs,check=True)
        if not completed(job):raise RuntimeError('Inspect the solver diagnostics.')
        return
    if job=='p225':parser.error('Extract the downstream stress histories.')
    source=root/'Inputs'
    extracted=workspace/'response'
    if options.task=='extract':
        loc=localpath(options.database) if options.database else jobs
        raw=workspace/'raw'/job
        raw.mkdir(exist_ok=True,parents=True)
        if not (loc/(job+'.odb')).exists():raise FileNotFoundError(job+'.odb')
        if (loc/(job+'.lck')).exists():raise RuntimeError('The database is still in use.')
        if any(raw.iterdir()) or (extracted/(job+'.npz')).exists():raise FileExistsError('Use a fresh extraction directory.')
        reader=(jobs/'intervention/kk_pair/reader/read_portable_odb.py')
        env=dict(os.environ,KK_NATIVE_DIR=str(loc),KK_FRESH_EXTRACT_OUT=str(raw))
        env.pop('KK_READER_SINGLE_STEP',None)
        script=os.path.relpath(reader,loc) if loc.drive==reader.drive else str(reader)
        subprocess.run([solver,'python',script,job],cwd=loc,env=env,check=True)
        if not (raw/(job+'_fields.npz')).is_file():raise RuntimeError('Solver reader did not return the requested fields.')
        convert(source,raw,extracted,job)
    compare(source,job,extracted)

if __name__=='__main__':main()
