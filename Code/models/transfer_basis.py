from pathlib import Path
import csv, hashlib, math, re, sys
from prepare_models import prescribed, blocks, compact
from window_selection import columns, write

def identify(source, influence):
    observations=columns(source/'loading/inputs/member_effects.csv')
    boundary=columns(source/'loading/inputs/torsion_influence.csv')
    local={(p['region'],int(p['dof'])):p for p in influence}
    routes={(p['member'],p['table_component']):p for p in boundary}
    assert len(observations)==1085 and len(routes)==20 and len(local)==30
    recovered={k:dict(r)for k,r in local.items()}
    summary=[]
    for mode in ['Fx','Mz']:
        for key in sorted(routes):
            j,k=key
            if k=='T' and mode=='Fx':continue
            rec=routes[key]
            pair=(rec['region'],int(rec['abaqus_local_dof']))
            obs=[(float(row['input']),float(row['response']))for row in observations if (row['member'],row['channel'],row['case'])==(j,k,mode)]
            assert len(obs)==len(set(v[0]for v in obs))==31 and min(x for x,y in obs)<0<max(x for x,y in obs)
            slope=math.fsum(x*y for x,y in obs)/math.fsum(x*x for x,y in obs)
            residual=max(abs(y-slope*x)for x,y in obs)
            assert residual<1.e-10
            normaliser=-200. if mode=='Fx' else 1.
            cnv=float(rec['conversion_to_N_mm'])
            sign=int(rec['table_to_boundary_sign'])
            assert sign in [-1,1] and cnv==(1000 if k=='P'else 1000000)
            coefficient=slope*normaliser*cnv*sign
            tag='per_q' if mode=='Fx'else'per_torsion_kNm'
            used=float(local[pair][tag])
            if mode=='Mz':assert abs(used-coefficient)<1.e-8
            rel=abs(coefficient-used)/max(1.e-8,abs(used),abs(coefficient))
            if mode=='Fx' and abs(coefficient-used)>1.e-6:
                recovered[pair][tag]=round(coefficient,6)
            summary.append(dict(member=j,local_dof=pair[1],region=pair[0],channel=k,case=mode,levels=len(obs),lowest=min(x for x,y in obs),highest=max(x for x,y in obs),slope=slope,max_residual=residual,sign=sign,unit=local[pair]['unit'],derived=coefficient,prescribed=used,rel_difference=rel))
    assert len(summary)==35
    return summary,list(recovered.values())

def generate(source,models,engineering):
    model=(source/'intervention/kk_pair')
    h=compact((model/'kkAB.inp').read_text('ascii'))
    r=compact((model/'kkRplus.inp').read_text('ascii'))
    b=columns(models/'influence.csv')
    summary,values=identify(source,b)
    old={(s['region'],int(s['dof'])):float(s['per_q'])for s in b}
    new={(s['region'],int(s['dof'])):float(s['per_q'])for s in values}
    dead={(s['region'],int(s['dof'])):float(s['permanent'])for s in b}
    changed={k for k in new if old[k]!=new[k]}
    assert len(changed)==3 and max(abs(old[k]-new[k]) for k in changed)<=100.000001
    def correct(part,q):
        count=0
        lines=[]
        for s in part.splitlines(keepends=True):
            if s.startswith('_PickedSet')and s.count(',')==2:
                name,dof,num=s.split(',')
                key=name,int(dof)
                if key in changed and float(num)==q*old[key]:
                    assert '-fatigue' in ''.join(lines[-6:])
                    count+=1
                    s=name+','+dof+','+format(new[key]*q,'.16g')+'\n'
            lines.append(s)
        y=''.join(lines)
        assert count==3
        v=prescribed(y)
        for k in new:assert abs(v[k]-(dead[k]+new[k]*q))<1.e-7
        return y
    head='*Heading\nLoad coefficients from the tower member data\n*Restart, read, step=7, inc=4, end step\n'
    manifest=[]
    for tag,u in [('basisH',h),('basisR',r)]:
        j=blocks(u)
        adjustment=(j['ADJUST']+j['LOCK'])if tag.endswith('R')else''
        body=correct(j['TEST1_04'],.25)+correct(j['TEST1_05'],-.25)+j['TEST1_06']
        payload=(head+adjustment+body).encode('ascii')
        f=models/(tag+'.inp')
        if f.exists():assert payload==f.read_bytes()
        else:f.write_bytes(payload)
        manifest.append(dict(job=tag,oldjob='hold',steps=body.count('*End Step')+adjustment.count('*End Step'),sha256=hashlib.sha256(payload).hexdigest()))
    write(models/'basis_jobs.csv',manifest)
    write(engineering/'load_coefficients.csv',summary)
    write(engineering/'recovered_influence.csv',values)
    write(models/'recovered_influence.csv',values)
if __name__=='__main__':generate(*[Path(s)for s in sys.argv[1:]])
