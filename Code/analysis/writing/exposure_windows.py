from pathlib import Path
import csv
import hashlib
import math
import json
import numpy as np

TAU = 1.10

def load(package, channel, stream):
    OLD=package/'competition/data'
    SN=package/'intervention/kk_pair/sn'
    prior = np.fromfile(OLD / (channel+'.bin'), '<f8').reshape((-1, 7), order='F')[:, 2]
    suffix, columns = ('_stream_f64.bin', 7) if stream else ('_damage_f64.bin', 5)
    damage = np.fromfile(SN / (channel+suffix), '<f8').reshape((-1, columns), order='F')
    return np.column_stack((prior, damage[:,1] if stream else damage[:,3],
                            damage[:,2]-damage[:,1] if stream else damage[:,1]))

def hull(intercept, slope, end):


    order = np.lexsort((intercept, -slope))
    ids, starts = [], []
    for k in order:
        if ids and slope[k] == slope[ids[-1]]:
            continue
        while ids:
            j = ids[-1]
            crossing = (intercept[k]-intercept[j])/(slope[j]-slope[k])
            if crossing > starts[-1]:
                break
            ids.pop()
            starts.pop()
        starts.append(crossing if ids else -math.inf)
        ids.append(k)
    return [(max(a, 0.), min(b, end), k)
            for k, a, b in zip(ids, starts, starts[1:]+[math.inf])
            if max(a, 0.) < min(b, end)]

def solve(package,grade,weld,stream):
    m = 2 if stream else 1
    main = load(package,'main_'+grade, stream)
    target_mask = np.zeros(len(main), bool)
    target_mask[3*1440:4*1440] = True
    tg = main[target_mask]
    other = np.vstack((main[~target_mask], load(package,'side_'+grade, stream), load(package,'weld_DNV_'+weld, stream)))
    allpts = np.vstack((tg,other))
    assert allpts.min() >= 0 and np.all(allpts[:,1] < 1)
    p,d,u = allpts.T
    end = np.min((1-d[p>0])/p[p>0])
    assert end <= np.min(1/p[p>0])
    fresh = tg.copy(); fresh[:,0] = 0
    cap_data = np.vstack((other,fresh))
    p,d,u = cap_data[cap_data[:,2] > 0].T
    b = m + (1-d)/u
    slope = -p/u
    a = hull(b,slope,end)



    domination = []
    for lo,hi,k in a:
        for x in [lo,hi]:
            line_difference=(b-b[k])+x*(slope-slope[k])
            domination.append(float(min(line_difference)/max(1,abs(b[k]+x*slope[k]))))
    assert min(domination) >= -1e-9
    t = tg[tg[:,2]>0]
    pt,qt,ut = t.T
    intervals = []
    checked = []
    for lo,hi,k in a:
        for z in (lo, (lo+hi)/2, hi):
            direct = np.min(m+(1-d-p*z)/u)
            via = m+(1-d[k]-p[k]*z)/u[k]


            checked.append(abs(via-direct)/max(1,abs(direct)))


        f0 = qt+(b[k]/TAU-m)*ut-1
        f1 = pt+slope[k]*ut/TAU
        for v0,v1 in zip(f0,f1):
            l,r=lo,hi
            if v1 > 0: l=max(lo,-v0/v1)
            elif v1 < 0: r=min(hi,-v0/v1)
            elif v0<=0:continue
            if l<r: intervals.append((l,r))
    merged=[]
    for l,r in sorted(intervals):
        if merged and l<merged[-1][1]: merged[-1]=(merged[-1][0],max(merged[-1][1],r))
        elif merged and l==merged[-1][1] and margin(l,tg,cap_data,m)>0:
            merged[-1]=(merged[-1][0],r)
        else: merged.append((l,r))


    roots=sorted(set([0.,end]+[float(z) for interval in merged for z in interval]))
    tests={43500.,44000.}
    for i,z in enumerate(roots):
        tests.update(float(math.floor(z)+j) for j in range(-2,4))
        if i+1<len(roots): tests.add((z+roots[i+1])/2)
        tests.update([z-1e-5,z+1e-5])
    ntested=0
    for n in tests:
        if not (0<=n<end):continue
        assert (margin(n,tg,cap_data,m)>0) == any(l<n<r for l,r in merged),(grade,weld,stream,n)
        ntested+=1
    assert max(checked)<1e-8
    stored_ratios = []
    with (package/'analysis/mechanism/critical_limits.csv').open(encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            if (row['bolt']!=grade or row['weld']!='DNV_'+weld or
                row['arm']!=('R_replay' if stream else 'R') or row['status']!='eligible'):
                continue
            n=float(row['n'])
            def at(z):
                p,d,u=z[z[:,2]>0].T
                return np.min(m+(1-d-n*p)/u, initial=np.inf)
            ratio=at(cap_data)/min(at(tg),at(other))
            stored_ratios.append(abs(ratio/float(row['gain'])-1))
    assert stored_ratios and max(stored_ratios)<1e-9
    return {'grade':grade,'weld':weld,'future':'continuous replay' if stream else 'closed finite probe',
            'admissible_until':float(end),'intervals':[[float(l),float(r)] for l,r in merged],
            'qualifying_width_blocks':float(sum(r-l for l,r in merged)),
            'qualifying_integer_count':sum(math.ceil(r)-math.floor(l)-1 for l,r in merged),
            'direct_checks':ntested,'maximum_cap_scaled_error':max(checked),'envelope_segments':len(a),
            'minimum_scaled_endpoint_difference':min(domination),
            'existing_valid_ages_checked':len(stored_ratios),'max_existing_gain_relative_error':max(stored_ratios),
            'old_rate_multiplier_ppm_around_44528':[[1e6*(l/44528-1),1e6*(r/44528-1)] for l,r in merged]}

def margin(n,tg,cap,m):
    p,d,u=cap[cap[:,2]>0].T
    cap_horizon=np.min(m+(1-d-n*p)/u)
    pt,qt,ut=tg.T
    return np.max(n*pt+qt+(cap_horizon/TAU-m)*ut)-1

def run(package,output):
    SN=package/'intervention/kk_pair/sn'
    OLD=package/'competition/data'
    BASE=package
    HERE=output
    results = [solve(package,g,w,s) for g in ('W3','F1','EC3') for w in ('normal','sector') for s in (False,True)]
    out=HERE/'Exposure_windows.json'
    out.write_text(json.dumps(results,ensure_ascii=False,indent=2),'utf8')
    files = [BASE/'analysis/mechanism/critical_limits.csv']
    for channel in ('main_W3','main_F1','main_EC3','side_W3','side_F1','side_EC3','weld_DNV_normal','weld_DNV_sector'):
        files.extend((OLD/(channel+'.bin'),SN/(channel+'_damage_f64.bin'),SN/(channel+'_stream_f64.bin')))
    manifest={}
    for f in files:
        with f.open('rb') as fd: manifest[f.relative_to(BASE).as_posix()]=hashlib.file_digest(fd,'sha256').hexdigest()
    (HERE/'Exposure_inputs_sha256.json').write_text(json.dumps(manifest,indent=2),'utf8')
    return results
