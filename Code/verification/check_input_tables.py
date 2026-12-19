from pathlib import Path
import gzip, hashlib, json
import numpy as np
import pandas as pd
here=Path(__file__).resolve().parent
base=here.parent
data=base/'competition/data'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p,**kwargs):return pd.read_csv(p,float_precision='round_trip',**kwargs)
manifest=read(data/'binary.csv')
source=read(data/'source.csv',dtype={'source':str})
total=0;origins=0
for row in manifest.itertuples():
    binary=data/(row.channel+'.bin');keyfile=data/(row.channel+'.keys.gz')
    assert sha(binary)==row.sha256 and sha(keyfile)==row.key_sha256
    keys=pd.Series(gzip.decompress(keyfile.read_bytes()).decode().splitlines(),dtype='str').str.replace(' ','',regex=False)
    assert len(keys)==row.rows and keys.is_unique
    A=np.fromfile(binary,'<f8').reshape(7,row.rows);total+=A.size
    rows=source[source.channel==row.channel]
    assert set(rows.source)=={'45','225','four'}
    for r in rows.itertuples():
        p=base/r.path;assert sha(p)==r.sha256;tab=read(p)
        assert np.array_equal(tab.material_key.str.replace(' ','',regex=False),keys)
        names=list(tab.columns[1:3]) if r.source!='four' else ['D_L0','D_L1','D_H0','D_H1']
        dest=[0,1 if r.source=='45' else 2] if r.source!='four' else [3,4,5,6]
        for name,i in zip(names,dest):assert np.array_equal(A[i],tab[name])
        origins+=1
F=read(data/'preload.csv').set_index('bolt_id').sort_index()
X=read(base/'loading/preload_source_288.csv')
X=X[X.group=='main'].pivot(index='bolt_id',columns='layout',values='SF1_N')
assert np.array_equal(X.loc[F.index,F.columns],F)
result={'decimal_sources':origins,'exact_binary_damage_values':total,'exact_retained_preload_values':int(F.size)}
assert (origins,total,F.size)==(30,3885840,72)
(here/'input_checks.json').write_text(json.dumps(result,indent=2),encoding='utf8')
print(result)
