from pathlib import Path
import sys,json,math
import numpy as np
from recover import table
from response import rows
from probe_fields import paired
from range_enclosure import bound,combine
from fractions import Fraction
def paired_end(source,out,tag,depth):
    V,labels=paired(source,tag)
    a,noise=combine(V,'main')
    curve=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())['main_W3']
    caps=rows(out/(tag+'_cap_ratio.csv'));onsets=rows(out/(tag+'_onsets.csv'));joint=rows(out/(tag+'_joint.csv'))
    result=[];detail=[]
    for j,mode in enumerate(('fixed','quantized')):
        z=[r for r in joint if r['mode']==mode]
        low=min(float(r['RendLo'])for r in z);high=max(float(r['RendHi'])for r in z)
        assert low>44521 and high<44522 and min(float(r['HendLo'])for r in z)>high
        half=1.25
        x=np.arange(-180.+half,180.,2*half);i=np.repeat(np.arange(30,40),len(x));t=np.tile(x,10)
        limit=math.inf;lo=math.inf;hi=0.
        for level in range(depth+1):
            keep=np.zeros(len(i),bool);u0=math.inf
            lo0=math.inf;hi0=0.;live=0
            for st in range(0,len(i),4800):
                s=slice(st,st+4800)
                p,h,b=[bound(co,i[s],t[s],half,curve,noise if v==0 else None)[j if v==0 else 0]for v,co in enumerate(a[:3])]
                with np.errstate(divide='ignore'):
                    lower=np.maximum(b[0],1.-high*p[1])/h[1]
                    upper=np.maximum(b[1],1.-low*p[0])/h[0]
                    c=((1.-b[1])<=high*p[1])&((1.-b[0])>=low*p[0])
                    top=b[1,c]/h[0,c]
                u0=min(u0,upper.min())
                lo0=min(lo0,lower.min())
                if np.any(c):
                    hi0=max(hi0,top.max())
                    live+=int(c.sum())
                keep[s]=c|(lower<=min(limit,u0)*(1.+1.e-11))
            limit=min(limit,u0)
            assert live and lo0<=min(hi0,limit)
            lo=lo0;hi=min(hi0,limit)
            detail.append(dict(case=tag,mode=mode,level=level,cells=len(t),candidates=live,radius=half,held04Lo=lo,held04Hi=hi))
            if level==depth:break
            half*=.5;t=(t[keep,None]+np.array([-half,half])).ravel();i=np.repeat(i[keep],2)
        assert lo>1.
        for view in ('normal','sector'):
            onset,=[q for q in onsets if q['view']==view and q['mode']==mode and q['threshold']=='heldSwitch']
            assert float(onset['onsetLo'])>44521
            rect,=[q for q in caps if q['view']==view and q['mode']==mode and int(q['n0'])==44521]
            assert int(rect['n1'])==44522
            a0,a1,b0,b1=[float(rect[key])for key in ('capHLo','capHHi','capRLo','capRHi')]
            assert a0>1. and b0>1.
            r0=float(onset['capRatioLo']);r1=float(onset['capRatioHi'])
            lower=max(r0,b0/min(a1,hi))*(1.-3.e-10)
            upper=max(r1,b1/lo)*(1.+3.e-10)
            assert lower<=upper,(tag,mode,view,lower,upper)
            result.append(dict(case=tag,mode=mode,view=view,endLo=low,endHi=high,controlLo=onset['onsetLo'],controlHi=onset['onsetHi'],
                              held04Lo=lo,held04Hi=hi,heldOtherLo=a0,heldOtherHi=a1,clearedLo=b0,clearedHi=b1,
                              capRatioLo=r0,capRatioHi=r1,ratioLo=lower,ratioHi=upper,
                              gainPpmLo=1.e6*(lower-1.),gainPpmHi=1.e6*(upper-1.)))
            print(tag,mode,view,1.e6*(lower-1.),1.e6*(upper-1.),flush=True)
    return result,detail
def verify(out,events):
    entries=rows(out/'common_limits.csv')
    assert len(entries)==20
    for row in entries:
        tag=row['case']
        witness,=[u for u in rows(events/(tag+'_boundaries.csv'))if u['curve']=='W3'and u['rule']=='finite'and u['view']==row['view'] and float(u['local'])==.0001]
        current=Fraction(witness['netC'])/max(Fraction(witness['netR']),Fraction(witness['netH']))
        assert Fraction(row['ratioLo'])<=current<=Fraction(row['ratioHi']),(row,current)
        assert float(row['endLo'])<=float(witness['R_end'])<=float(row['endHi'])
        assert float(row['controlLo'])<=float(witness['H_to04'])<=float(row['controlHi'])
        if float(row['controlHi'])<float(row['endLo']):
            assert float(row['held04Hi'])<float(row['heldOtherLo'])
        if float(row['controlLo'])>float(row['endHi']):
            assert float(row['held04Lo'])>float(row['heldOtherHi'])
    print('Paired endpoint tests',len(entries),flush=True)
def study(source,out,events):
    allrows=[];stages=[]
    for tag in ('full','fine','tight','coupled','slip'):
        r,d=paired_end(source,out,tag,19)
        allrows.extend(r);stages.extend(d)
    table(out/'common_limits.csv',allrows);table(out/'common_steps.csv',stages)
    verify(out,events)
if __name__=='__main__':study(*map(Path,sys.argv[1:4]))
