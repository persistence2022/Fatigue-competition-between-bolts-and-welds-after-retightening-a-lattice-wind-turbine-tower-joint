from pathlib import Path
import csv, re, sys
import numpy as np
from recover import table
from response import rows

def parse(folder,job):
    def numeric(value):
        return float(re.sub(r'(?<=[0-9])([+-]\d+)$',r'E\1',value.replace('D','E')))
    def get(part,pattern,missing=None):
        values=re.findall(pattern+r'\s+([+\-\.\dED]+)',part)
        if not values:
            if missing is not None:return missing
            raise ValueError((job,pattern,part[-170:]))
        return numeric(values[-1])
    a=folder/(job+'.msg')
    txt=a.read_text(errors='replace')
    sta=(folder/(job+'.sta')).read_text(errors='replace')
    assert 'COMPLETED SUCCESSFULLY'in sta
    keys={}
    for line in sta.splitlines():
        val=line.split()
        if len(val)>=9 and all(q.isdecimal()for q in val[:6]):
            keys[tuple(map(int,val[:3]))]=int(val[5])
    steps=re.split(r'S T E P +(\d+) +S T A T I C',txt)[1:]
    data=[]
    for num,step in zip(steps[::2],steps[1::2]):
        if job.startswith(('coupled','slip')) and int(num)<=4:continue
        chunks=re.split(r'INCREMENT +(\d+) STARTS\.\s+ATTEMPT NUMBER\s+(\d+),',step)[1:]
        for inc,att,part in zip(chunks[::3],chunks[1::3],chunks[2::3]):
            if 'TIME INCREMENT COMPLETED' not in part:continue
            part=part.split('TIME INCREMENT COMPLETED')[0]
            k=int(num),int(inc),int(att)
            force=get(part,'LARGEST SCALED RESIDUAL FORCE')
            ref=get(part,'TIME AVG. FORCE')
            cc=get(part,'LARGEST CORRECTION TO DISP.',0.)
            du=get(part,'LARGEST INCREMENT OF DISP.',0.)
            v=get(part,'MAX. PENETRATION ERROR',None)
            contact=get(part,'MAX. CONTACT FORCE ERROR',None)
            if not ref>0:raise ValueError(job)
            data.append(dict(job=job,step=k[0],inc=k[1],maxResidual_N=abs(force),meanForce_N=ref,
                scaledResidual=abs(force/ref),maxDisp_mm=abs(du),correction_mm=abs(cc),
                penetration_mm=abs(v),contactError_N=abs(contact)))
            assert k in keys
    if len(data)!=len([k for k in keys if not (job.startswith(('coupled','slip')) and k[0]<=4)]):raise ValueError(('steps',job,len(data),len(keys)))
    return data

def verify(source,out,tags):
    from collections import defaultdict
    rows0=rows(source/'response/iteration_equilibrium.csv')
    out.mkdir(exist_ok=True,parents=True)
    ret=[]
    assert set(v['job']for v in rows0)==set(tags)
    for tag in tags:
        z=np.load(source/('response/'+tag+'.npz'))
        u=[v for v in rows0 if v['job']==tag]
        group=defaultdict(list)
        assert len(z['step'])==len(u)
        for k,v in enumerate(u):
            assert int(v['inc'])==z['increment'][k]
            code=z['step'][k].split('_')[0]
            group[code].append(v)
            assert abs(float(v['maxResidual_N'])/float(v['meanForce_N'])-float(v['scaledResidual']))<1.e-13
        for name,a in group.items():
            ret.append(dict(job=tag,path=name,points=len(a),**{key:max(float(t[key])for t in a)for key in ('maxResidual_N','scaledResidual','penetration_mm','contactError_N','correction_mm')}))
    table(out/'residuals.csv',ret)

if __name__=='__main__':
    task,base,out,*tags=sys.argv[1:]
    if task=='extract':
        data=[]
        for tag in tags:
            arr=parse(Path(base),tag)
            print(tag,len(arr),max(v['scaledResidual']for v in arr),flush=True)
            data.extend(arr)
        table(Path(out),data)
    elif task=='summary':verify(Path(base),Path(out),tags)
    else:raise ValueError(task)
