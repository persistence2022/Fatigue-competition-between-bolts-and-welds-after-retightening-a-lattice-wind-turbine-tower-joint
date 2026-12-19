from pathlib import Path
import os,sys,json,hashlib,csv,time
sys.dont_write_bytecode=True
import numpy as np
from odbAccess import openOdb
o=Path(__file__).resolve().parents[2]
src=o/'kk_pair/reader'
sys.path.insert(0,str(src))
from native_output_identity import ExactContributionLedger,unique_beam_values
from lossless_numeric_io import native_data
from c3d8r_selected_nodal import SelectedC3D8RReader
reg=src/'registry'
w=Path(os.environ.get('KK_NATIVE_DIR',o/'KK_native')).resolve()
out=Path(os.environ.get('KK_FRESH_EXTRACT_OUT',o/'kk_pair')).resolve();out.mkdir(exist_ok=True)
nam=sys.argv[-1]
import re
new=bool(re.fullmatch('hold|retighten|coupledPrior|(?:coupled|slip)D2[HR]|(?:fine|mesh|solid|coupled|slip|tight|basis)[HR]|(?:D[1-7]|D1[cd]|D2p|D4x)[HR]',nam))
engineering=nam.startswith('D') or nam=='coupledPrior' or nam.startswith(('coupledD2','slipD2'))
assert new or nam in ['kkAB','kkBA','kkRplus','source','liveAB','liveBA']
hist=(nam=='source');live=nam.startswith('live')
def digest(f):
    v=hashlib.sha256()
    with f.open('rb')as stream:
        for chunk in iter(lambda:stream.read(1048576),b''):v.update(chunk)
    return v.hexdigest()
def read_csv(f):
    with f.open(encoding='utf-8-sig') as stream:return list(csv.DictReader(stream))
def dump_csv(f,fields,rows):
    with f.open('w',newline='',encoding='utf-8-sig') as stream:
        wr=csv.writer(stream);wr.writerow(fields);wr.writerows(rows)
import gzip
geom=reg/'registered_surface_sampling.json.gz'
raw_geometry=gzip.decompress(geom.read_bytes())
meta=json.loads(next(src.glob('*_odb_manifest.json')).read_text('utf-8-sig'))
assert meta['registered_weld_sampling_geometry_sha256']==hashlib.sha256(raw_geometry).hexdigest()
geometry=json.loads(raw_geometry.decode('utf-8-sig'))
points={(p['hotspot'],p['station'],p['fraction_t']):p for p in geometry['points'] if p['status']=='verified_exterior_Q1_face'}
stations=[];labels={};wkeys=[]
for h in geometry['hotspots']:
    for station in h['stations']:
        name=h['hotspot'];key=(name,station['station'])
        if not all((*key,r) in points for r in [.5,1.5]):continue
        pair=[points[(*key,r)]for r in [.5,1.5]]
        for r in pair:labels.setdefault(r['instance'],set()).update(r['node_labels'])
        stations.append((station,pair));wkeys.append([name,station['station'],h['instance'],*station['toe_xyz']])
assert len(stations)==1396
reader=SelectedC3D8RReader(labels,str(reg))
def tensor(v):
    a,b,c,d,e,f=v;return np.array([[a,d,e],[d,b,f],[e,f,c]])
def weld(fr,db):
    nodal=reader.read(fr,db)
    avg={k:np.mean(v,axis=0)for k,v in nodal.items()}
    rows=[]
    for st,pair in stations:
        raw=[]
        for p in pair:
            V=tensor(sum(float(ww)*avg[(p['instance'],n)] for ww,n in zip(p['weights'],p['node_labels'])))
            if 'projection_basis_columns'in p:
                B=np.asarray(p['projection_basis_columns'],float).T
                V=B.T@V@B
            raw.append(V)
        T=1.5*raw[0]-.5*raw[1]
        if 'projection_basis_columns'in pair[0]:
            Q=np.array(st['surface_basis_columns'],float).T
            T=Q@T@Q.T
        n=np.array(st['toe_normal']);t=np.array(st['toe_tangent'])
        rows.append([n@T@n,t@T@t,n@T@t])
    return np.asarray(rows)
node_ids=[int(r['node']) for r in read_csv(o/'patch_geometry.csv')]
local={k:i for i,k in enumerate(node_ids)}
types=['CPRESS','CSHEAR1','CSHEAR2','COPEN','CSLIP1','CSLIP2','CSHEARF','CNORMF']
def contact(fr):
    arr=np.full((len(local),12),np.nan)
    count={}
    for field,fo in fr.fieldOutputs.items():
        key=field.split()[0]
        if key not in types or 'ASSEMBLY_FLX/ASSEMBLY_FLS' not in field:continue
        index=types.index(key) if key!='CNORMF' else 9
        for v in fo.values:
            if v.instance.name!='TZ0913-2-RAD-2':continue
            vv=np.array(native_data(v),float).reshape(-1)
            if np.max(abs(vv))>=1e30: continue
            rr=local[int(v.nodeLabel)]
            assert np.isnan(arr[rr,index])
            arr[rr,index:index+len(vv)]=vv
            count[key]=count.get(key,0)+1
    assert np.isfinite(arr[:,[0,1,2]]).all(),count
    assert count.get('COPEN',0)>5000,count
    return arr
mapping={}
for b in read_csv(src/'bolt_pretension_mapping.csv'):
    for e in b['all_element_labels'].split(','):
        mapping[(b['instance'],int(e),1)]=b['bolt_id']
bk=sorted(mapping)
assert len(bk)==960
def beam(fr,db):
    arr={}
    for field in ['SF','SM']:
        part=fr.fieldOutputs[field]
        for name in ['LS2-1','LS1-1']:
            sub=part.getSubset(region=db.rootAssembly.instances[name])
            ledger=ExactContributionLedger()
            for v in unique_beam_values(sub,field,name,ledger):
                k=(name,int(v.elementLabel),int(v.integrationPoint))
                if nam.startswith(('mesh','coupled','slip')) and k not in mapping:
                    assert (name=='LS1-1' and 720<int(k[1])<=2160) or (name=='LS2-1' and 240<int(k[1])<=720)
                    continue
                assert k in mapping and field not in arr.get(k,{})
                arr.setdefault(k,{})[field]=list(native_data(v))
    return np.asarray([list(arr[k]['SF'])+list(arr[k]['SM']) for k in bk],dtype=float)
if hist:
    work=list(w.glob('parent225_*/kk_r060_spatial180_monotone0125_full.odb'))
    target=w/'parent225.odb' if (w/'parent225.odb').is_file() else (work[0] if work else w/'kk_r060_spatial180_monotone0125_full.odb')
elif live:

    target=w/(nam+'.odb')
else:target=w/(nam+'.odb')
ix=None;reactions=[];nodes=None
if new:
    parent=gzip.decompress((o/'kk_pair/parent225.inp.gz').read_bytes()).decode('ascii').replace('\r','')
    fixed=re.search(r'\*Nset, nset=_PickedSet2674, internal, instance=TZ0913-2-rad-2\n([^*]+)',parent)
    labels=set(int(x)for x in re.findall(r'\d+',fixed.group(1)))
def support(fr,db):
    global ix,nodes
    inst=db.rootAssembly.instances['TZ0913-2-RAD-2']
    rf=fr.fieldOutputs['RF'].getSubset(region=inst).values
    if ix is None:
        ix=[(i,int(v.nodeLabel))for i,v in enumerate(rf)if int(v.nodeLabel)in labels]
        assert len(ix)==len(labels)==len(set(e for i,e in ix))
        nodes=np.asarray([inst.getNodeFromLabel(n).coordinates for i,n in ix],float)
    force=[]
    for i,n in ix:
        value=rf[i]
        assert int(value.nodeLabel)==n and str(value.precision)=='DOUBLE_PRECISION'
        force.append(value.dataDouble)
    force=np.asarray(force,float)
    return np.r_[force.sum(0),np.cross(nodes,force).sum(0)]
os.chdir(str(target.parent))
db=openOdb(path=target.name,readOnly=True)
frames=[];contacts=[];beams=[];welds=[];history=[]
try:
    print(nam,db.diagnosticData.jobStatus,flush=True)
    if not live and not os.environ.get('KK_READER_SINGLE_STEP'):assert 'COMPLETED_SUCCESSFULLY' in str(db.diagnosticData.jobStatus)
    for s,step in db.steps.items():
        if hist and s!='Step-4':continue
        if new:
            if s.startswith('Step-'):continue
        elif nam=='kkRplus':
            if not (s in ('ADJUST','LOCK') or s.startswith('TEST1_')):continue
        elif not hist and not (s.startswith('HIST') or s.startswith('TEST')):continue
        if os.environ.get('KK_READER_SINGLE_STEP') and s!=os.environ['KK_READER_SINGLE_STEP']:continue
        for region,historyreg in step.historyRegions.items():
            for field,raw in historyreg.historyOutputs.items():
                if region!='Assembly ASSEMBLY' and 'ASSEMBLY_FLX/ASSEMBLY_FLS' not in field:continue
                for u,v in raw.data:
                    history.append([s,region,field.strip().split()[0],float(u),float(v)])
        for j,fr in enumerate(step.frames):
            if os.environ.get('KK_READER_SINGLE_STEP') and (s!=os.environ['KK_READER_SINGLE_STEP'] or j!=1):continue
            if hist and j!=11:continue
            if not hist and fr.frameValue<1e-12:continue
            start=time.time()
            if new:
                assert all(str(fr.fieldOutputs[key].values[0].precision)=='DOUBLE_PRECISION'for key in ('S','SF','SM','RF'))
                reactions.append(support(fr,db))
            cc=contact(fr) if not engineering else np.empty((0,12))
            bb=beam(fr,db);ww=weld(fr,db)
            assert np.isfinite(bb).all() and np.isfinite(ww).all()
            frames.append([s,j,fr.incrementNumber,float(fr.frameValue),int(np.isfinite(cc[:,3]).sum()),int(np.isfinite(cc[:,6]).sum())])
            contacts.append(cc);beams.append(bb);welds.append(ww)
            print('frame',s,j,'shape',cc.shape,bb.shape,ww.shape,'seconds',round(time.time()-start,2),flush=True)
finally:db.close()
assert len(frames)>0
if new and not os.environ.get('KK_READER_SINGLE_STEP'):
    assert len(set(a[0]for a in frames))=={'coupledPrior':3,'hold':6,'retighten':5,'fineH':3,'fineR':5,'tightH':3,'tightR':5,'basisH':3,'basisR':5,'meshH':6,'meshR':5,'solidH':6,'solidR':5,'coupledH':6,'coupledR':5,'slipH':6,'slipR':5}.get(nam,{'D1c':9,'D1d':81,'D2p':51}.get(nam[:-1],17))
    assert all(abs(a[3]-1)<1e-10 for i,a in enumerate(frames) if i+1==len(frames) or frames[i+1][0]!=a[0])
if not new and not hist and not live and not os.environ.get('KK_READER_SINGLE_STEP'):assert len(set(a[0]for a in frames))==(5 if nam=='kkRplus' else 9)
dump_csv(out/(nam+'_frames.csv'),['step','frame','increment','time','valid_COPEN','valid_CSHEARF'],frames)
dump_csv(out/(nam+'_history.csv'),['step','region','variable','time','value'],history)
dump_csv(out/(nam+'_beam_keys.csv'),['instance','element','integration_point','bolt_id'],[[*k,mapping[k]]for k in bk])
dump_csv(out/(nam+'_weld_keys.csv'),['hotspot','station','instance','x_mm','y_mm','z_mm'],wkeys)
np.savez_compressed(str(out/(nam+'_fields.npz')),beam=np.array(beams),contact=np.array(contacts),weld=np.array(welds),node_ids=np.array(node_ids))
if new:np.save(str(out/(nam+'_reactions.npy')),np.array(reactions))
source_files=[src/'bolt_pretension_mapping.csv',src/'native_output_identity.py',src/'lossless_numeric_io.py',src/'c3d8r_selected_nodal.py',geom]+list(reg.glob('mesh_*.npz'))
report=dict(name=nam,odb=target.name,odb_bytes=target.stat().st_size,n_frames=len(frames),inputs={str(f.relative_to(o)):digest(f)for f in source_files},exact_duplicate_blocks=len(getattr(reader,'duplicate_audit',[])))
(out/(nam+'_extraction.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
print('PASS',len(frames),flush=True)
