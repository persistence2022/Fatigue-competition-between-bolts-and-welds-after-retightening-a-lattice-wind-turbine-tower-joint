from decimal import Decimal
from pathlib import Path
import csv
import subprocess
import sys

base=Path(__file__).resolve().parent
out=base/'tables'
out.mkdir(parents=True,exist_ok=True)

def records(name):
    with (base/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def publish(name,head,values):
    with (out/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        csv.writer(f).writerows([head,*values])

def table_two():
    selected=[v for v in records('results/decision.csv')
              if (v['kind'],v['old'],v['future'],v['bolt'],v['weld'],v['view'])==('absolute','W225','U','W3','DNV','normal')
              and float(v['n']) in (43500,44000) and float(v['radius']) in (0,45,180)]
    assert len(selected)==len({(v['n'],v['radius']) for v in selected})==6
    rows=[[format(float(v['n']),',.0f'),format(float(v['radius']),'.0f'),format(float(v['lower']),'.4f'),format(float(v['upper']),'.4f')]
          for v in sorted(selected,key=lambda s:(float(s['n']),float(s['radius'])))]
    publish('Table_2',['Prior blocks','Half-width (°)','Best lower ratio','Best upper ratio'],rows)

def relative_change(value):
    if not value:
        return 'ND'
    change = Decimal(value) - 1
    if not change:
        return '0.0000'
    if abs(change) < Decimal('0.01'):
        mantissa, exponent = format(change, '.4E').split('E')
        powers = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')
        return mantissa.replace('-', '−') + '×10' + str(int(exponent)).translate(powers)
    return format(change, '.4f').replace('-', '−')

def horizon_values(row):
    ratio = row['clear_over_adjusted']
    return [relative_change(row['adjusted_over_held']),
            format(Decimal(ratio), '.4f') if ratio else 'ND',
            relative_change(row['adjusted_clear_over_held'])]

def horizons():
    fields=['adjusted_over_held','clear_over_adjusted','adjusted_clear_over_held']
    values=records('analysis/writing/Table_S1.csv')
    assert len(values)==42
    compact=[]
    all_rows=[]
    for v in sorted(values,key=lambda s:(['W3','F1','EC3'].index(s['resistance']),int(s['prior_blocks']),s['weld'])):
        labels=[format(int(v['prior_blocks']),','),v['weld'].removeprefix('DNV_').capitalize()]
        status=v['adjusted_status']
        states={'survives':'Survives','prefix_crossing':'Initial limit','prior_crossing':'Prior limit'}
        entries=horizon_values(v)
        all_rows.append([v['resistance'],*labels,*entries,states[status]])
        if v['resistance']=='W3' and int(v['prior_blocks']) in (43500,44000,44527,44528,44529):
            compact.append([*labels,*entries,states[status]])
    extra=records('analysis/writing/Net_horizons.csv')
    for v in sorted(extra,key=lambda s:(int(s['prior_blocks']),s['weld'])):
        if v['resistance']=='W3' and int(v['prior_blocks']) in (44530,44531):
            assert v['held_status']==v['adjusted_clear_status']=='survives'
            assert v['adjusted_status']=='prefix_crossing' and not v[fields[0]] and not v[fields[1]]
            compact.append([format(int(v['prior_blocks']),','),v['weld'].removeprefix('DNV_').capitalize(),
                            *horizon_values(v),'Initial limit'])
    assert len(compact)==14 and sum(r.count('ND') for r in all_rows)==10 and sum(r.count('ND') for r in compact)==12
    headings=['R/H−1','C/R','C/H−1']
    publish('Table_3',['Prior blocks','Weld stress',*headings,'R status'],compact)
    publish('Table_S1',['Curve','Prior blocks','DNV',*headings,'Status of R'],all_rows)


def common_bounds():
    bounds=records('analysis/writing/Common_bounds.csv')
    spans=records('analysis/writing/Common_segments.csv')
    lines=[]
    for b in bounds:
        if b['bolt']!='W3' or b['reference_set']!='HR':
            continue
        selected=[s for s in spans if all(s[k]==b[k] for k in ('bolt','weld','counting','reference_set'))]
        assert len(selected)==3 and [s['reference'] for s in selected]==['R','R','H']
        assert 'main_04' in selected[1]['reference_point']
        assert b['attained']=='True' and selected[2]['start']==b['bound_exposure']
        points=[selected[1]['start'],selected[2]['start'],b['common_end_exclusive']]
        gain=Decimal(b['gain_supremum_percent'])*10000
        lines.append([b['weld'].removeprefix('DNV_').capitalize(),b['counting'].capitalize(),
                      *[format(Decimal(x),',.4f') for x in points],format(gain,'.4f')])
    assert len(lines)==4
    publish('Table_4',['Weld stress','Counting','Switch','Crossover','End of R','Gain (ppm)'],lines)

def intervals_and_reports():
    subprocess.run([sys.executable,'-B',str(base/'summarise_supplement.py')],cwd=base,check=True)
    intervals=records('tables/summaries/Table_S2.csv')
    rows=[]
    for v in intervals:
        keys=['start_exclusive','end_exclusive','width_blocks','lower_rate_change_ppm','upper_rate_change_ppm']
        row=[format(float(v[k]),',.4f').replace('-','−') for k in keys]
        rows.append([v['weld'].capitalize(),{'closed finite probe':'Finite','continuous replay':'Replay'}[v['counting']],*row])
    publish('Table_S2',['DNV','Count','Start','End','Width','Lower ppm','Upper ppm'],rows)
    reports=records('tables/summaries/Table_S3.csv')
    keys=['unobserved','target_only','best_at_most_one','all_observed','requires_multiple']
    val=[[v['prior'],v['future'],v['target']]+[format(int(v[k]),',') for k in keys] for v in reports]
    val.append(['Total','','']+[format(sum(int(v[k]) for v in reports),',') for k in keys])
    publish('Table_S3',['Prior','Future','Bolt','None','Target','Best one','All','Multiple'],val)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with Python assertions enabled')
    table_two()
    horizons()
    common_bounds()
    intervals_and_reports()
