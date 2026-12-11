import csv
import json
import hashlib
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

def run(package, output):
    src=package/'competition/data'
    def array(ch):
        return np.fromfile(src/(ch+'.bin'),'<f8').reshape((-1,7),order='F')
    with (package/'competition/config.json').open(encoding='utf8') as f:
        cfg=json.load(f)
    dsrc=package/'analysis/target_selection/target_opportunity.csv'
    with dsrc.open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
    lookup={(r['old'],r['future'],r['bolt'],r['weld']+'_'+r['view'],float(r['x'])):r for r in rows if int(r['radius'])==180}
    names=cfg['old']
    arg=np.arange(144)
    shiftgrid=np.array([np.roll(arg,-k) for k in range(144)])
    field_cache={}; field_hashes={}
    for name in ['main_'+k for k in cfg['choices']]+['side_'+k for k in cfg['choices']]+['weld_'+k for k in cfg['welds']]:
        field_cache[name]=array(name)
        with (src/(name+'.bin')).open('rb') as f: field_hashes[name]=hashlib.file_digest(f,'sha256').hexdigest()
    tally=defaultdict(list); errors=[]; raw_case_count=0; second_values=set(); guaranteed_count=0
    target_counts=Counter(); bound_file=output/'Distinct_field_candidate_bounds.csv'
    with bound_file.open('w',newline='',encoding='utf8') as dest:
        writer=csv.writer(dest)
        writer.writerow(['old','future','bolt','weld','view','exposure','main_bolt','full_circle_lower','full_circle_upper'])
        for old,new in cfg['pairs']:
            if old==new: continue
            oi,ni=old-1,new-1
            for grade in cfg['choices']:
                hr_cache={}
                A=field_cache['main_'+grade]
                P=np.ascontiguousarray(A[:,oi].reshape((24,10,144)))
                U=np.ascontiguousarray(A[:,ni].reshape((24,10,144)))
                future_max=U.max(axis=(1,2))
                with np.errstate(divide='ignore'):
                    fresh=1/future_max

                    invu=np.ascontiguousarray(np.moveaxis(1/U[:,:,shiftgrid],2,0))
                side=field_cache['side_'+grade]
                for wid in cfg['welds']:
                    weld=field_cache['weld_'+wid]
                    scale=max(P.max(),side[:,oi].max(),weld[:,oi].max())
                    with np.errstate(divide='ignore'):
                        for exposure in cfg['x']:
                            n=exposure/scale
                            if n not in hr_cache:
                                ratio=(1-n*P)*invu
                                times=np.min(ratio,axis=(2,3))
                                hr_cache[n]=(np.min(times,axis=0),np.max(times,axis=0))
                            lo,hi=hr_cache[n]
                            other=min(np.min((1-n*side[:,oi])/side[:,ni]),np.min((1-n*weld[:,oi])/weld[:,ni]))
                            bounds=[];lower_bounds=[]
                            for j in range(24):
                                cap=min(other,np.min(np.delete(hi,j)))
                                upper=min(cap,fresh[j])/min(cap,lo[j])
                                lower_cap=min(other,np.min(np.delete(lo,j)))
                                lower=min(lower_cap,fresh[j])/min(lower_cap,hi[j])
                                bounds.append(upper)
                                lower_bounds.append(lower)
                                writer.writerow([names[oi],names[ni],grade,*wid.split('_'),exposure,j+1,lower,upper])
                            top,second=sorted(bounds,reverse=True)[:2]
                            row=lookup[(names[oi],names[ni],grade,wid,exposure)]
                            errors.extend([abs(top/float(row['upper'])-1),abs(second/float(row['runnerUpUpper'])-1),
                                           abs(max(lower_bounds)/float(row['lower'])-1)])
                            guaranteed_count+=int(max(lower_bounds)>cfg['tau']+cfg['tie'])
                            assert second==1.0
                            viable=[j+1 for j,b in enumerate(bounds) if b>cfg['tau']+cfg['tie']]
                            assert len(viable)==int(row['viableTargets'])
                            second_values.add(second);raw_case_count+=1
                            if viable: target_counts[(names[oi],names[ni],viable[0])]+=1
    assert raw_case_count==1344 and max(errors)<1e-10 and guaranteed_count==0
    for r in rows:
        group='identical field' if r['old']==r['future'] else 'distinct fields'
        tally[(group,int(r['radius']))].append(r)
    summary=[]
    for (category,width),rr in sorted(tally.items()):
        count=[int(r['viableTargets']) for r in rr]; loss=[float(r['minimumWorstLoss']) for r in rr]
        summary.append(dict(field_pair=category,half_width_degrees=width,configurations=len(rr),
                    none=sum(x==0 for x in count),unique=sum(x==1 for x in count),multiple=sum(x>=2 for x in count),
                    maximum_worst_loss=max(loss),any_positive_worst_loss=sum(x>cfg['tie'] for x in loss)))
    with (output/'Registration_strata.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
    return dict(distinct_field_cases=raw_case_count,action_bounds=24*raw_case_count,guaranteed_cases=guaranteed_count,
                runner_up_values=list(second_values),maximum_scaled_difference=max(errors),
                qualifying_candidate_counts={str(key):val for key,val in target_counts.items()},
                raw_field_sha256=field_hashes,opportunity_table_sha256=hashlib.sha256(dsrc.read_bytes()).hexdigest())
