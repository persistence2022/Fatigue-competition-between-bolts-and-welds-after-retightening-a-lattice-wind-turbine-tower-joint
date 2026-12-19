from pathlib import Path
import csv,json,sys
import numpy as np
study=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(study/'Code/models'))
from continuation import sequences,index,section_labels,project,rain,rotate

def estimates():
    source=study/'Inputs'
    curves=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())
    curve=curves['weld']
    knee=curve['lower_range_MPa'][0]
    a,b=curve['log10A']
    assert curve['slopes']==[3,5]
    station='TC1-18/0'
    i=section_labels(source,index(source)[2])['DNV'].index(station)
    with np.load(source/'histories/W225.npz') as archive:
        thickness=float(archive['DNV_thickness'][i])
    factor=max(1.,thickness/curve['reference_thickness_mm'])**curve['thickness_exponent']
    folder=study/'Derived/engineering'
    def read(name):
        with (folder/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:
            return [r for r in csv.DictReader(f) if r['n']=='0']
    records=read('continuation_large')
    nominal=read('continuation')
    for rule,expect in [('normal',5),('sector',4)]:
        r=[p for p in nominal if p['count']=='window' and p['view']==rule and p['case'] in {'D'+str(z) for z in range(1,8)}]
        assert len(r)==7 and sum(p['HGroups']=='side' for p in r)==expect
        assert all(p['HGroups'] in ('side',rule) for p in r)
    groups=read('continuation_groups')
    result=[]
    for case in ['D2','coupledD2','slipD2','D2p3']:
        sequence=sequences(source,case)
        v=sequence[1]['DNV'][:,i].astype(float)*factor
        dx,dy,dt=np.ptp(v,axis=0)
        for count in ('window','cyclic'):
            r,=[p for p in records if p['case']==case and p['count']==count and p['view']=='sector']
            assert r['HPoints']==r['RPoints']==station
            h=float(r['Hlo'])
            t=float(r['Rhi'])
            limit=max(dx,dy)+dt+2*float(r['errorMPa'])+1.e-8
            assert limit>=knee
            rate=max(limit**3*10.**(-a),knee**5*10.**(-b))
            charge=(len(v)-1)*rate/2.
            assert 0.<charge<1.
            m=int(r['initial'])
            upper=(m+(t-m)/(1.-charge))/h
            simple=t/h/(1.-charge)
            assert t/h<=upper<=simple<.9993
            ref,=[p for p in groups if p['case']==case and p['arm']=='H' and p['group']=='sector' and p['count']==count]
            assert ref['position']==station
            degrees=float(ref['angle'])
            direction=np.radians(degrees)
            weights=factor*np.array([np.cos(direction)**2,np.sin(direction)**2,np.sin(2*direction)])
            parts=[]
            for episode in sequence[2:]:
                projected=project(episode,'DNV',i,0,degrees,thickness)
                rows=episode['DNV'][:,i]
                assert np.abs(rows@weights-projected).max()<1.e-10
                peak=int(np.argmax(projected))
                trough=int(np.argmin(projected))
                components=(rows[peak]-rows[trough])*weights
                span=np.ptp(projected)
                assert abs(components.sum()-span)<1.e-10
                damage=rain(projected if count=='window' else rotate(projected),curve)
                parts.append((peak,trough,components,span,damage))
            held,adjusted=parts
            assert held[:2]==adjusted[:2]
            assert abs(held[4]/float(ref['sampleRepeat'])-1.)<1.e-10
            change=adjusted[2]-held[2]
            percentage=100.*(adjusted[4]/held[4]-1.)
            assert abs(change.sum()-adjusted[3]+held[3])<1.e-10
            assert change.sum()>4.*float(r['errorMPa']) and percentage>0.
            result.append(dict(history=case,rule=count,station=station,samples=len(v),thickness_mm=thickness,
                         range_x_MPa=dx,range_y_MPa=dy,range_shear_MPa=dt,range_bound_MPa=limit,
                         charge_bound=charge,ratio_upper=t/h,zero_charge_upper=upper,conservative_upper=simple,
                         minimum_loss_percent=100.*(1.-simple),held_direction_deg=degrees,
                         peak_index=held[0],trough_index=held[1],held_range_MPa=held[3],adjusted_range_MPa=adjusted[3],
                         contribution_x_MPa=change[0],contribution_y_MPa=change[1],contribution_shear_MPa=change[2],
                         held_damage=held[4],adjusted_damage=adjusted[4],damage_increase_percent=percentage))
    return result

def output(path):
    result=estimates()
    with path.open('w',encoding='utf-8',newline='') as f:
        stream=csv.DictWriter(f,fieldnames=list(result[0]))
        stream.writeheader()
        stream.writerows(result)
    print('DLC 2.4a sector bound on the life ratio with no initial damage in the retightened state',max(x['conservative_upper'] for x in result))

if __name__=='__main__':
    output(Path(sys.argv[1]))
