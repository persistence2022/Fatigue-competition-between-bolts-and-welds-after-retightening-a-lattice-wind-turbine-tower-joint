from pathlib import Path
import argparse, hashlib, json, shutil, os, csv, gzip, sys, subprocess
sys.dont_write_bytecode=True
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
root=Path(__file__).resolve().parent
source=root/'Inputs'
model=root/'Code/models'
sys.path.insert(0,str(model))
def run(*args,here):
    subprocess.run([str(a) for a in args],cwd=here,check=True)
def call(script,*args):
    run(sys.executable,'-B',model/(script+'.py'),*args,here=work)
def capacity():
    threshold=int(os.environ.get('STUDY_FREE_MB','0'))
    if threshold<=0 or os.name!='nt':return
    import ctypes,time
    pool=(ctypes.c_ulonglong*8)()
    pool[0]=64
    while True:
        if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(pool)):raise OSError('Memory status unavailable')
        if min(pool[2],pool[4])>=threshold*1048576:return
        time.sleep(20)
def matlab(mode,folder):
    capacity()
    exe=os.environ.get('MATLAB_EXECUTABLE') or shutil.which('matlab')
    if not exe:raise FileNotFoundError('Point MATLAB_EXECUTABLE to MATLAB.')
    path=''.join("addpath('"+p+"');"for p in ('competition','analysis/target_selection','intervention')if (folder/p).is_dir())
    run(exe,'-batch',path+"maxNumCompThreads(3);"+mode,here=folder)
def put(src,dest):
    dest.parent.mkdir(exist_ok=True,parents=True)
    shutil.copy2(src,dest)
def hashfile(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def overlay(folder,groups):
    for d in [root/'Code',source]:
        for k in groups:
            if (d/k).is_dir():
                shutil.copytree(d/k,folder/k,dirs_exist_ok=True)
def controls():
    p=work/'controls'
    overlay(p,['intervention','verification','loading','primary_tables','competition'])
    q=p/'loading/inputs'
    with (q/'section_records.zip').open('wb') as f:
        for i in range(1,5):
            with (q/('section_records.zip.part'+str(i))).open('rb') as z:shutil.copyfileobj(z,f)
    for test in ['loading/rebuild_domain','verification/check_input_tables']:
        run(sys.executable,'-B',p/(test+'.py'),here=p)
    for test in ('run_reduced','return_test','verify_return','mismatch','pair_metrics','repeat_diagnostic','angular_extrema','check_contact_equilibrium'):
        run(sys.executable,'-B',p/'intervention'/(test+'.py'),here=p)
    if not options.python_only:
        matlab("validate_pair;validate_probe",p)
def decks():
    d=work/'engineering'
    d.mkdir(exist_ok=True,parents=True)
    call('window_selection',source,d)
    call('load_support',source,d)
    call('leverage',source,d)
    call('prepare_models',source,d/'all_vertices.csv',decksdir)
    call('transfer_basis',source,decksdir,d)
    call('shape',source,d)
    call('subdivide',source,decksdir)
    call('interior',source,decksdir,'coupled')
    call('solid_map',source,decksdir,d)
    call('contact_stiffness',decksdir)
    call('diagnostic',source,decksdir)
    with gzip.open(source/'intervention/kk_pair/parent225.inp.gz','rb') as g:
        (decksdir/'p225.inp').write_bytes(g.read())
    overlay(decksdir,['intervention'])
    put((decksdir/'influence.csv'),d/'influence.csv')
    put((decksdir/'beam_coordinates.csv'),d/'beam_coordinates.csv')
    put((decksdir/'interior_nodes.csv'),d/'interior_nodes.csv')
def rates(step):
    where=work/('rates' if step==.05 else 'rates025')
    from recover import extract
    for tag in json.loads((source/'competition/config.json').read_bytes())['old']:
        extract(source,where,tag,step)
    return where
def grid(where,stride,reg):
    from recover import table
    from angular_manifest import manifest
    from response import rows
    p=work/('combined'+str(stride) if reg==stride else 'fixed_reports')
    overlay(p,['competition','analysis/target_selection'])
    manifest(source,where,stride)
    m=rows(where/'angular.csv')
    (p/'rates').mkdir(exist_ok=True,parents=True)
    for row in m:row.update(file='../../rates/'+row['file'])
    table(p/'rates/angular.csv',m)
    f=p/'competition/config.json'
    cfg=json.loads(f.read_bytes())
    cfg.update(materialStep=.05*stride,step=.05*reg)
    f.write_text(json.dumps(cfg,indent=2),'utf-8')
    matlab("run_competition('analysis');target_selection;"+("reading_locations;" if reg==stride==1 else ""),p)
def screen():
    a=rates(.05)
    if not options.python_only:
        for s in [1,2,5,50]:grid(a,s,s)
        grid(a,1,50)
    capacity()
    call('reconcile',source,a,work/'direct')
    call('observations',a,work/'slots')
    if not options.python_only:
        call('reconcile','verify',work/'combined1/results',work/'direct')
    if not options.primary_only:
        c=rates(.025)
        capacity()
        call('reconcile',source,c,work/'direct025',1,15,250)
        call('observations',c,work/'slots025',1,1,250)
        call('exclusion',source,a,work/'selection')
        call('existence',source,a,work/'selection')
        call('reversal',source,a,c,work/'selection')
        call('continuum_check',source,work)
        call('angular_factors',c,work/'coverAll')
def intervention():
    a=rates(.05)
    call('bound_tests',source)
    tags=['single','full','fine','tight','coupled','slip']
    for t in tags:
        call('probe_fields',source,work/'cards',t)
        call('actions',source,a,work/'cards',work/'events',t)
        if t=='full':call('populations',source,a,work/'cards',work/'events',t,work/'popfull')
        call('range_enclosure',source,work/'enclose',t,19)
    call('periodic_prior',source,work/'periodic',work/'cards',work/'events',work/'enclose')
    call('cyclic_check',source,work/'perturb','full','fine','tight','coupled','slip')
    call('probe_identity',source,work/'events',work/'perturb','full','fine','tight','coupled','slip')
    call('transition',source,a,work/'cards',work/'events',work/'charges','full')
    call('mechanics',source,work/'probes',*tags)
    call('precision',source,work/'events',work/'perturb',*tags)
    call('timing',source,work/'enclose',work/'events','full','fine','closed','tight','coupled','slip')
    call('common_limit',source,work/'enclose',work/'events')
    call('ratio_bounds',source,work/'enclose',work/'perturb',*tags)
    call('thread_conditions',source,work/'perturb')
    call('state_error',source,work/'perturb')
    call('stress_limits',work/'enclose',work/'perturb','full','fine','closed','tight','coupled','slip')
    call('phase_window',source,work/'enclose',work/'cphase',19)
    call('phase_window',source,work/'enclose',work/'cphase',13,1)
    call('reading_bounds',source,work/'sens',14)
    call('continuous_reports',source,work/'report_cache',work/'sens',.05)
def engineering():
    from response import balance
    decks()
    tags=['D1','D1c','D1d','D2','D3','D4','D5','D6','D7']
    w=work/'engineering/all_vertices.csv'
    jobs=['hold','retighten','fineH','fineR','tightH','tightR','coupledH','coupledR','slipH','slipR','coupledPrior','coupledD2H','coupledD2R','slipD2H','slipD2R','basisH','basisR']+[c+s for c in tags+['D4x','D2p'] for s in 'HR']
    balance(source,decksdir,w,work/'bal',jobs)
    call('iteration','summary',source,work/'bal',*jobs)
    arm=work/'engineering/recovered'
    call('probe_fields',source,arm/'cards','basis')
    call('actions',source,rates(.05),arm/'cards',arm/'events','basis')
    call('range_enclosure',source,arm/'enclose','basis',19)
    call('paths',source,rates(.05),w,work/'windows',*tags)
    if not (work/'enclose/full_populations.csv').exists():call('range_enclosure',source,work/'enclose','full',19)
    call('prior_comparison',source,work/'enclose',work/'enclose')
    call('mesh_window',source,work/'windows')
    call('paired_intervals',source,work/'enclose',work/'windows',*tags)
    call('window_transfer',source,work/'engineering',work/'windows')
    call('density',source,work/'engineering',work/'windows')
    call('path_components',source,w,work/'windows',*tags)
    call('transient',source,work/'enclose',work/'windows',19,*tags)
    put(work/'windows/window_populations.csv',work/'engineering/window_populations.csv')
    call('whole_records',source,work/'engineering',work/'enclose',work/'windows',*[j for j in tags if len(j)==2])
    call('spectrum',source,work/'windows')
    call('off_support',source,work/'rates',work/'engineering',work/'enclose',work/'windows',work/'challenge')
    call('peak_test',source,work/'enclose',work/'peaks','full','fine','tight','coupled','slip',*tags)
    call('reserve',source,work/'enclose',work/'peaks','full','fine','tight','coupled','slip',*tags)
    call('azimuth_span',source,work/'peaks','full','fine','tight','coupled','slip',*tags)
    call('gauges',source,work/'peaks','full','fine','tight','coupled','slip')
    call('return_paths',source,w,work/'windows')
    call('mixture',source,work/'enclose',work/'windows')
    call('continuation',source,work/'enclose',work/'windows',19,*tags,'D4x','coupledD2','slipD2','D2p1','D2p2','D2p3')
    call('window_errors',source,work/'enclose',work/'windows','D1','D2','D3','D4','D5','D6','D7','D2p3','coupledD2','slipD2')
    call('matched_horizons',source,work/'enclose',work/'windows')
def contrasts(results,destination):
    for file in ('actions_and_exposure.py','timing.py','record_bounds.py'):
        run(sys.executable,'-B',root/'Code/comparisons'/file,
            '--results',results,'--out',destination,here=work)
    run(sys.executable,'-B',root/'Code/comparisons/weld_directions.py',
        '--results',results,'--timing',destination,'--out',destination,here=work)
    run(sys.executable,'-B',root/'Code/comparisons/exposure_conditions.py',
        '--results',results,'--out',destination,here=work)
    for file in ('record_order.py', 'stress_channels.py', 'path_competition.py',
                 'orthogonal_bending.py', 'intervention_checks.py', 'fatigue_bounds.py'):
        run(sys.executable,'-B',root/'Code/comparisons'/file,
            '--results',results,'--out',destination,here=work)
def verify():
    from response import rows
    from evidence import validate
    for row in rows(root/'Files.csv'):
        if hashfile(root/row['file'])!=row['sha256']:raise ValueError(row['file'])
    call('bound_tests',source)
    validate(root/'Derived',source,work)
    contrasts(root/'Derived',work/'comparisons')
    import pandas as pd
    products = sorted((work/'comparisons').glob('*.csv'))
    if {f.name for f in products} != {f.name for f in (root/'Derived/comparisons').glob('*.csv')}:
        raise ValueError('Unexpected set of comparison tables.')
    for file in products:
        original=root/'Derived/comparisons'/file.name
        pd.testing.assert_frame_equal(pd.read_csv(file),pd.read_csv(original),rtol=1.e-8,atol=1.e-13)
def figures():
    p=root/'Code/art'
    exe=os.environ.get('MATLAB_EXECUTABLE') or shutil.which('matlab')
    if not exe:raise FileNotFoundError('Point MATLAB_EXECUTABLE to MATLAB.')
    run(exe,'-batch',"addpath('"+str(p).replace("'","''")+"'); draw_study",here=work)
    run(sys.executable,'-B',p/'finish_vectors.py',work/'Figures',here=work)
def stamp_files(files,where):
    keys=hashlib.sha256()
    for q in sorted(set(files),key=lambda t:t.as_posix()):
        key=q.relative_to(where).as_posix().encode()
        keys.update(len(key).to_bytes(8,'big')+key+hashfile(q).encode())
    return keys.hexdigest()

def scope():
    import numpy as np,pandas as pd,platform
    shared=[]
    for base,omit in [(source,source/'response'),(root/'Code',root/'Code/art')]:
        shared.extend(t for t in base.rglob('*')if t.is_file()and omit not in t.parents and '__pycache__'not in t.parts)
    shared.append(Path(__file__).resolve())
    env=[sys.version,platform.system(),platform.machine(),np.__version__,pd.__version__]
    return dict(program=stamp_files(shared,root),runtime=env)

def responses(mode):
    if mode not in ('engineering','intervention'):return ''
    base=source/'response'
    if mode=='engineering':
        files=[p for p in base.iterdir() if p.is_file()]
    else:
        names=['hold','retighten']+[k+w for k in ('fine','tight','coupled','slip') for w in 'HR']
        files=[base/(t+'.npz')for t in names]
    return stamp_files(files,base)

def products(name):
    folders=dict(controls=['controls'],
        screen=['combined1','combined2','combined5','combined50','fixed_reports','direct','direct025','slots','slots025','selection','coverAll','coverB'],
        intervention=['cards','events','probes','enclose','charges','popfull','sens','cphase','perturb'],
        engineering=['engineering','windows','challenge','peaks','bal'])
    items=[p for folder in folders[name]for p in (work/folder).rglob('*.csv')if not(p.parent==work/'enclose'and p.name.startswith('prior_'))]
    if name=='engineering':items.extend((work/'enclose').glob('prior_*.csv'))
    if not items:raise ValueError('Missing analysis tables in '+name)
    return stamp_files(items,work)
def commit_stamp():
    temp=stamp.with_suffix('.tmp')
    temp.write_text(json.dumps(record,indent=1),encoding='utf-8')
    os.replace(temp,stamp)
def component(name,fn):
    fingerprint=responses(name)
    if name in record and record[name]['fields']!=fingerprint:raise ValueError('Changed response fields require a new workspace.')
    if name=='engineering':
        old=record.get('intervention')
        if old and old['fields']!=responses('intervention'):raise ValueError('The action fields changed.')
    record.pop(name,None)
    commit_stamp()
    fn()
    if (name in ('controls','screen')and options.python_only)or(name=='screen'and options.primary_only):return
    if scope()!=record['scope'] or fingerprint!=responses(name):raise ValueError('Calculation dependencies changed during '+name)
    entry=dict(fields=fingerprint,results=products(name))
    if name in ('controls','screen'):
        exe=os.environ.get('MATLAB_EXECUTABLE')or shutil.which('matlab')
        engine=Path(exe).resolve()
        folder=engine.parent.parent/'VersionInfo.xml'
        entry['matlab']=hashfile(engine)
        if folder.is_file():entry['release']=hashfile(folder)
    record[name]=entry
    commit_stamp()
def assemble():
    if scope()!=record['scope']:raise ValueError('Calculation inputs changed')
    for name in ('controls','screen','intervention','engineering'):
        if name not in record:raise ValueError('Complete the '+name+' stage first.')
        if record[name]['fields']!=responses(name)or record[name]['results']!=products(name):
            raise ValueError('Stale results in '+name)
    if record['screen']['matlab']!=record['controls']['matlab']or record['screen'].get('release')!=record['controls'].get('release'):
        raise ValueError('Use the same MATLAB executable across the calculations.')
    from evidence import collect,validate
    collect(work,source,work/'Derived')
    validate(work/'Derived',source,work)
    contrasts(work/'Derived',work/'Derived/comparisons')

def main():
    global work,options,decksdir,record,stamp
    cli=argparse.ArgumentParser(description='Calculate the fatigue competition in a lattice tower joint.')
    cli.add_argument('--work',required=True,type=Path)
    cli.add_argument('--stage',choices=['controls','decks','intervention','screen','engineering','all','figures','verify','collect'],default='verify')
    cli.add_argument('--python-only',action='store_true')
    cli.add_argument('--primary-only',action='store_true')
    options=cli.parse_args()
    if not __debug__:cli.error('Use Python without -O.')
    work=options.work.resolve()
    if work.is_relative_to(root) or root.is_relative_to(work):cli.error('Use a separate calculation directory.')
    work.mkdir(exist_ok=True,parents=True)
    stamp=work/'.study'
    settings=scope()
    if any(work.iterdir()) and not stamp.is_file():cli.error('Start with an empty work directory.')
    if stamp.is_file():
        record=json.loads(stamp.read_bytes())
        if record.get('scope')!=settings:cli.error('Choose a fresh workspace for these inputs and programs.')
    else:
        record={'scope':settings}
        commit_stamp()
    decksdir=work/'models'
    stage=options.stage
    if stage=='verify':verify()
    if stage=='decks':decks()
    for key,fn in [('controls',controls),('screen',screen),('intervention',intervention),('engineering',engineering)]:
        if stage in (key,'all'):component(key,fn)
    if stage in ('collect','all')and not options.primary_only and not options.python_only:assemble()
    if stage=='figures':figures()
if __name__=='__main__':main()
