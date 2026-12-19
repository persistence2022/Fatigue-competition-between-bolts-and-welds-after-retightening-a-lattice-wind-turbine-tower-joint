from pathlib import Path
import math,sys,json
from fractions import Fraction as F
from continuation import examine,summarize,sequences
from prior_comparison import load_block
from response import rows,index
from paths import section_labels
from recover import table
import numpy as np
def compare(inp,bounds,out,prior,tag):
    caps=rows(bounds/'prior_capacity.csv')
    floors={r['group']:float(r['low'])for r in caps if r['key']=='prior'and r['mode']=='fixed'}
    assert len(floors)==5
    floors['M04']=floors['04']
    references=rows(bounds/'full_joint.csv')
    base=[r for r in references if r['mode']=='quantized']
    low=min(float(r['priorLo'])for r in base);high=max(float(r['priorHi'])for r in base)
    hist='matched'if tag=='coupledD2'else 'reference'
    info=[r for r in rows(out/'mesh_window_summary.csv')if r['history']==hist and r['mode']=='fixed']
    assert len(info)==2
    a=min(float(r['priorLo'])for r in info);b=max(float(r['priorHi'])for r in info)
    assert a<=floors['04']<=b
    left=min(float(r['RLo'])for r in info)
    right=max(float(r['RHi'])for r in info)
    assert left<=right<min(float(r['HLo'])for r in info)<=a
    bands={}
    for n in (44000,44519,44520,44521):
        bands['absolute',n]=(float(n),float(n))
        bands['fraction',n]=(n*a/high-1.e-8,n*b/low+1.e-8)
    assert math.floor(left)==math.floor(right)
    for n in range(math.floor(left)-3,math.floor(left)+1):
        bands['integer',n]=(float(n),float(n))
    selected=sorted({0.}|{t for band in bands.values() if band[1]<left for t in band})
    keys=section_labels(inp,index(inp)[2])
    laws=json.loads((inp/'intervention/kk_pair/sn/curves.json').read_bytes())
    result=[];detail=[]
    seq=sequences(inp,tag)
    for error,d in ((0.,19),(.01,9)):
        pts=[]
        for g in ('M04','other','side','normal','sector'):
            group='main' if g in ('M04','other') else 'side' if g=='side' else 'DNV'
            law=laws[group+'_W3'if group!='DNV'else'weld']
            pts+=examine(inp,prior,seq,g,law,keys[group],floors[g],d,1,error,ages=selected,rounding=False)
        detail.extend(dict(case=tag,errorMPa=error,**r)for r in pts)
        for count in ('window','cyclic'):
            for view in ('normal','sector'):
                sets={t:summarize(pts,t,count,view)for t in selected}
                for (timing,n),(i,j)in bands.items():
                    valid=j<left
                    state='both' if valid else ('R exhausted'if i>=right and error==0. else 'outside common range')
                    if i>=b:state='prior exhausted'
                    output=dict(case=tag,history=hist,errorMPa=error,view=view,count=count,scale=timing,n=n,
                                refLo=low,refHi=high,priorLo=a,priorHi=b,nLo=i,nHi=j,endLo=left,endHi=right,state=state)
                    for k in 'HRC':
                        output[k+'lo']=sets[j][k+'lo']if valid else None
                        output[k+'hi']=sets[i][k+'hi']if valid else None
                        output[k+'sitesLo']=sets[i][k+'Points']if valid else ''
                        output[k+'sitesHi']=sets[j][k+'Points']if valid else ''
                    for h,r in ('RH','CH','CR'):
                        output[h+r+'lo']=output[h+'lo']/output[r+'hi']if valid else None
                        output[h+r+'hi']=output[h+'hi']/output[r+'lo']if valid else None
                    if valid:assert output['RHlo']<=output['RHhi'] and output['CHlo']<=output['CHhi']
                    result.append(output)
                    if n==44521 or (timing=='integer'and n==math.floor(left)):print(tag,error,count,view,timing,output['state'],output['RHhi'],output['CHlo'],flush=True)
    table(out/'matched_horizons.csv',result)
    table(out/'matched_points.csv',detail)
    validate(out)
def validate(out):
    system=rows(out/'matched_horizons.csv');detail=rows(out/'matched_points.csv')
    assert len(system)==96
    assert len(set(tuple(row[k]for k in ('view','count','errorMPa','scale','n'))for row in system))==96
    collected={}
    for rec in detail:
        p,b,u=[F(rec[k])for k in ('samplePrior','sampleInitial','sampleRepeat')]
        val=1+(1-F(rec['n'])*p-b)/u
        assert val>1
        assert abs(float(val)/float(rec['sampleHorizon'])-1)<1.e-9
        assert float(rec['lo'])<=float(rec['sampleHorizon'])*(1.+1.e-10)<=float(rec['hi'])*(1.+2.e-10)
        key=(rec['errorMPa'],rec['count'],rec['n'],rec['arm'],rec['group'])
        assert key not in collected
        collected[key]=val
    for row in system:
        n=F(row['n']);i=F(row['nLo']);j=F(row['nHi'])
        if row['scale']=='fraction':
            assert i<=(n*F(row['priorLo'])/F(row['refHi']))<=n*F(row['priorHi'])/F(row['refLo'])<=j
        else:assert i==j==n
        if row['state']!='both':
            assert j>=F(row['endLo']) and not row['RHlo']
            continue
        assert j<F(row['endLo'])
        groups=['M04','other','side',row['view']]
        for time in ('nLo','nHi'):
            def horizon(action):
                return min(collected[(row['errorMPa'],row['count'],'0.0' if action=='C'and g=='M04'else row[time], 'R' if action=='C'else action,g)]for g in groups)
            for h,k in ('RH','CH','CR'):
                r=horizon(h)/horizon(k)
                assert float(row[h+k+'lo'])*(1.-1.e-8)<=float(r)<=float(row[h+k+'hi'])*(1.+1.e-8)
    print('Horizon comparisons with the same mesh and prior',len(system),len(detail),flush=True)
if __name__=='__main__':
    inp,bounds,out=map(Path,sys.argv[1:4])
    compare(inp,bounds,out,load_block(inp),'coupledD2')
