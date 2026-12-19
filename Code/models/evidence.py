from pathlib import Path
import sys,csv,json,itertools,math,shutil
import numpy as np
from response import rows,index
from recover import table
from convergence import compare,read
from probe_fields import paired
def collect(work,source,destination,partial=False,control=None,decks=None):
    src=work
    if control is None:control=work/'controls'
    if decks is None:decks=work/'engineering'
    def deliver(x,sub,name=''):
        if not x.is_file() and partial:return
        dest=destination/sub/(name or x.name)
        dest.parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(x,dest)
    for name in ['loading','intervention','intervention/kk_pair']:
        for x in (control/name).glob('*.csv'):
            if (source/name/x.name).exists():continue
            if x.name in ('matlab_projection.csv','matlab_pair_check.csv'):continue
            deliver(x,name)
    for x in (src/'combined1/results').glob('*.csv'):
        if x.stem!='runtime':deliver(x,'screen')
    deliver(src/'combined1/analysis/target_selection/target_opportunity.csv','screen')
    for x in (src/'direct').glob('*.csv'):
        if x.stem=='choice_witness':deliver(x,'screen')
    for x in (src/'slots').glob('*.csv'):
        if x.stem not in ['sensor_direct','reading_locations']:deliver(x,'readings')

    for folder,name in [('events','actions'),('probes','mechanics'),('enclose','bounds'),('slots025','dense'),('direct025','dense'),('charges','actions'),('popfull','populations'),('sens','readings'),('cphase','bounds'),('bal','response'),('perturb','sensitivity'),('windows','engineering'),('challenge','challenge'),('selection','selection'),('peaks','extremes')]:
        for p in (src/folder).glob('*.csv'):
            if partial and folder in ('slots025','direct025'):continue
            if folder=='slots025' and p.stem not in ['reading_locations','sensor_direct']:continue
            if folder=='direct025' and p.stem!='screen_direct':continue
            if folder=='enclose' and p.stem.endswith('_search') and p.stem!='full_search':continue
            if folder=='events' and p.stem.endswith('_segments') and p.stem!='full_segments':continue
            deliver(p,name,p.name)
    for x in (src/'cards').glob('*_increments.csv'):deliver(x,'actions',x.name)
    for x in decks.glob('*.csv'):deliver(x,'engineering')
    for folder,k in [('cards','actions'),('events','actions'),('enclose','bounds')]:
        for x in (decks/'recovered'/folder).glob('basis_*.csv'):
            if not x.stem.endswith(('_search','_segments')):deliver(x,k)
    if (src/'combined50/analysis/target_selection/target_opportunity.csv').is_file():
        compare(work,destination/'angles',not partial)
        from continuum_check import deliver as transfer_boxes
        transfer_boxes(work,destination/'angles')
        deliver(work/'coverAll/angular_factors.csv','angles')
    elif not partial:raise FileNotFoundError('Finish the angular study first.')
def rain(stress,c):
    z=[]
    for x in stress:
        x=float(x)
        if z and x==z[-1]:continue
        while len(z)>1 and (x-z[-1])*(z[-1]-z[-2])>=0:z.pop()
        z.append(x)
    result=[]
    while len(z)>1:
        dif=[abs(x-y)for x,y in zip(z[1:],z)]
        k=dif.index(min(dif))
        if k==0:result.append(dif[k]);z.pop(0)
        elif k+2==len(z):result.append(dif[k]);z.pop()
        else:result.extend([dif[k],dif[k]]);del z[k:k+2]
    def damage(r):
        j=0 if r>=c['lower_range_MPa'][0]else 1
        return 0. if r<c['cutoff_MPa']else .5*r**c['slopes'][j]/10**c['log10A'][j]
    return math.fsum(damage(r)for r in result)
def project(s,name,idx,num,ang,thick):
    q=math.radians(ang);u=math.cos(q);v=math.sin(q)
    if name=='main' or name=='side':
        r=21.653 if name=='main' else 12.095
        f,m,n=s['beam'][:,idx+(0 if name=='main'else 240)].T
        return (f+4.*(m*v-n*u)/r)/(math.pi*r*r)
    l,g,w=s['DNV'][:,idx].T
    return (l*u*u+g*v*v+2*w*u*v)*max(1.,thick/25.)**.2
def point_test(source,tablepath,case):
    curves=json.loads((source/'intervention/kk_pair/sn/curves.json').read_bytes())
    V,wkeys=paired(source,'full' if case=='closed' else case)
    err=[]
    for v in rows(tablepath):
        if float(v['local'])!=.0001:continue
        n=int(v['n'])
        for arm in 'HRVC':
            if not v[arm]:continue
            name,num,ang=v[arm+'_point'].rsplit('/',2)
            k=int(num)-1
            if len(name)==3 and name[0] in 'MS' and name[1:].isdigit():
                pop='main' if name[0]=='M' else 'side'
                law=curves[pop+'_'+v['curve']]
                assert int(name[1:])==k//10+1
                thick=None
            else:
                pop='DNV';law=curves['weld']
                k=wkeys.index([name,int(num)])
                thick=V[0]['DNV_thickness'][k]
            p,h,a,r=[project(d,pop,k,num,float(ang),thick)for d in V]
            def loop(seq):
                j=int(np.argmax(seq))
                return list(seq[j:])+list(seq[:j+1])
            if case=='closed':p=loop(p)
            px=0. if arm in 'VC' and name=='M04' else rain(p,law)
            if arm in 'HV':cost=rate=rain(h,law)
            else:
                rate=rain(r,law)
                if v['rule']=='finite':cost=rain([h[0],*a,*r[1:]],law)
                elif v['rule']=='separate':cost=rain([h[0],*a],law)+rate
                else:cost=rate
            m=1
            if v['rule']=='replay':
                m=2
                if arm in 'HV':cost=rain([*h,*h],law);rate=rain(loop(h),law)
                else:cost=rain([h[0],*a,*r[1:],*r],law);rate=rain(loop(r),law)
            pred=m+(1-cost-n*px)/rate
            e=abs(pred/float(v[arm])-1.)
            assert e<1.e-6,(case,v['rule'],arm,n,pred,v[arm],e)
            err.append(e)
    assert len(err)>0
    print('Direct rainflow at governing directions',case,len(err),max(err),flush=True)
def markers(dest):
    from collections import Counter
    known={
        'screen/decision':(['force0','forceFloor'],8064,'nan'),
        'populations/population_limits':(['horizon'],96,'inf'),
        'populations/critical_limits':(['target_keep','other_main','side','target_clear'],32,'inf'),
        'populations/exclusion_cases':(['retained','cleared'],64,'inf')}
    result={}
    for name,(fields,n,code) in known.items():
        found=Counter()
        for row in rows(dest/(name+'.csv')):
            observed={k for k,v in row.items()if v.casefold()in ('nan','inf','infinity','-inf','-infinity')}
            relevant=(row['old']in ('L0','L1','H0','H1')) if name.startswith('screen')else (row['bolt']=='EC3')
            if name.endswith('population_limits'):relevant &= row['population'] in ('target','rivals','side')
            if name.endswith('exclusion_cases'):relevant &= row['excluded_code'] in ('2','3')
            assert observed==(set(fields)if relevant else set()),(name,row)
            if not relevant:continue
            assert all(row[k].casefold()==code for k in fields)
            if code=='nan':assert row['forceId']=='0'
            if name.endswith('exclusion_cases'):assert row['gain']==''
            if name.endswith('critical_limits'):assert math.isfinite(float(row['keep_system'])) and float(row['gain'])==1.
            found.update(observed)
        assert found==Counter({k:n for k in fields}),(name,found)
        result[name]=dict(found)
    return result

def validate(dest,source,work):
    markers(dest)
    import exclusion,existence,reversal
    exclusion.verify(dest/'selection')
    existence.validate(dest/'selection')
    reversal.cuts(source)
    reversal.check(dest/'selection')
    from continuum_check import validate as interval_verification
    interval_verification(dest/'angles',dest/'dense/screen_direct.csv',dest/'screen/decision.csv')
    from angular_factors import verify as cross_factors
    cross_factors(dest/'angles',dest/'angles',dest/'dense')
    from response import balance
    from tempfile import TemporaryDirectory
    for tag in ['full','fine','tight','coupled','slip','single','closed','basis']:
        point_test(source,dest/'actions'/(tag+'_actions.csv'),tag)
        from decimal import Decimal as D
        for u in rows(dest/'actions'/(tag+'_boundaries.csv')):
            h,r,c=[D(u['net'+k])for k in 'HRC']
            assert min(h,r,c)>=D('0.999999999999')
            assert D(u['atNet'])<=min(D(u[k+'_end'])for k in 'HRC')
            value=float((c/max(h,r)-1)*1000000)
            assert math.isclose(value,float(u['maxNet_ppm']),abs_tol=1.e-9,rel_tol=1.e-12)
    for name in ('full','fine','tight','coupled','slip','closed','basis'):
        box=rows(dest/'bounds'/(name+'_joint.csv'))
        for v in rows(dest/'actions'/(name+'_actions.csv')):
            if not(float(v['local'])==.0001 and v['curve']=='W3' and v['rule']=='finite'):continue
            for b in (q for q in box if q['view']==v['view']and q['n']==v['n']):
                for k in ['H','R','V','C','RH','CH','CR','CV']:
                    if v[k]:
                        assert float(b[k+'Lo'])<=float(v[k])*(1+1.e-9) and float(v[k])*(1-1.e-9)<=float(b[k+'Hi']),(v,b,k)
    left=rows(dest/'bounds/phase_window.csv');right=rows(dest/'bounds/phase_window_rounded.csv')
    assert len(left)==len(right)==4
    for row in left:
        z,=[r for r in right if r['profile']==row['profile']]
        for key in ('firstInteger','lastInteger'):assert row[key]==z[key]
        assert float(z['endFailure'])<=float(row['endFailure'])<=float(row['startSuccess'])<=float(z['startSuccess'])
        assert float(z['priorLo'])<=float(row['priorLo'])<=float(row['priorHi'])<=float(z['priorHi'])
        assert math.floor(float(z['endFailure']))+1==math.floor(float(z['startSuccess']))+1==int(z['firstInteger'])
        assert math.ceil(float(z['priorHi']))-1==math.ceil(float(z['priorLo']))-1==int(z['lastInteger'])
    counted=0
    for row in rows(dest/'sensitivity/stress_margin.csv'):
        if not row['needHi']:continue
        tag=row['case']
        v,=[r for r in rows(dest/'actions'/(tag+'_actions.csv'))if r['view']==row['view'] and r['curve']=='W3' and r['rule']=='finite' and float(r['local'])==.0001 and int(r['n'])==int(row['n'])]
        h,r,c=[float(v[k])for k in ('H','R','C')]
        assert 1.<r<h<c
        x=1.-(r-1.)/(h-1.)
        assert float(row['needLo'])<=x<=float(row['needHi'])
        assert float(row['arrestLo'])<=h-r<=float(row['arrestHi'])
        assert abs((h-r)/(h-1.)-x)<1.e-12
        if tag=='full' and row['mode']=='quantized'and int(row['n'])==44521:counted+=1
    assert counted==2
    rates=read(dest/'sensitivity/repeat_witness.csv')
    stats=read(dest/'sensitivity/repeat_horizons.csv')
    assert (rates.pointIdentityError<1.e-8).all()
    for name in ('full','fine','tight','coupled','slip'):
        s=stats[(stats['case']==name)&(stats.arm=='R')&(stats.n<=44000)]
        assert len(s)==12 and (s.extraRatio>=s.ratioAtReplay-1.e-8).all() and (s.extraRatio<=s.ratioAtFinite+1.e-8).all()
    for item in rows(dest/'sensitivity/cyclic_ranges.csv'):
        assert int(item['comparisons'])==4*int(item['sections'])*int(item['orientations'])
    comp=rows(dest/'sensitivity/joint_ratios.csv')
    assert len(comp)==12
    for r in comp:
        tag=r['case']
        match,=[v for v in rows(dest/'actions'/(tag+'_actions.csv'))if v['view']==r['view'] and v['curve']=='W3' and v['rule']=='finite' and float(v['local'])==.0001 and int(v['n'])==44000]
        value=(float(match['R'])/float(match['H'])-1.)*1.e6
        assert float(r['separateLoPPM'])<=float(r['pairedLoPPM'])<=value<=float(r['pairedHiPPM'])<=float(r['separateHiPPM'])
        root=1.e6*math.tanh(.1*math.log((float(match['R'])-1.)/(float(match['H'])-1.)))
        assert float(r['errorLoPPM'])<=root<=float(r['errorHiPPM'])
    examples=rows(dest/'sensitivity/storage_example.csv')
    assert len(examples)==4 and float(examples[2]['ratioUpperPPM'])<0.<float(examples[0]['nominalLoPPM'])
    info=rows(dest/'angles/screen_convergence.csv')
    assert len(info)==6
    s=read(dest/'screen/decision.csv');obs=read(dest/'screen/sensor_budget.csv')
    dense=read(dest/'dense/screen_direct.csv')
    for key in ['old','future','bolt','weld','view','radius','kind']:assert np.all(s[key]==dense[key])
    assert len(s)==20224 and sum(s.kind=='grid')==20160 and len(obs)==20736
    from continuous_integrity import verify as verify_reports
    verify_reports(dest/'readings',dest/'dense')
    row=next(x for x in info if float(x['shift'])==.05)
    assert sum((s.kind=='grid')&(dense.status!=s.status))==int(row['statusChanged'])
    assert sum(obs.minSensors>=0)==int(row['success'])
    w=read(dest/'engineering/window_limits.csv');d=read(dest/'engineering/window_differences.csv')
    assert len(w)==18 and len(d)==72
    assert set(w.case)==set(['D1c','D1d']+['D'+str(j)for j in range(1,8)]) and set(w.knots)=={9,17,81}
    from transient_check import verify as verify_use
    verify_use(source,dest/'engineering',sorted(set(w.case)))
    from thread_conditions import verify as check_threads
    check_threads(source,dest/'sensitivity')
    from state_check import verify as check_states
    check_states(source,dest/'sensitivity')
    from prior_comparison import verify as check_rescaled
    check_rescaled(dest/'bounds')
    from fibre_check import check,spans
    check(source,dest/'engineering',sorted(set(w.case)))
    spans(dest/'extremes',['full','fine','tight','coupled','slip']+sorted(set(w.case)))
    from paths import capacity_delta
    ledger=rows(dest/'engineering/window_populations.csv')
    for r in w.itertuples():
        cur=[q for q in ledger if q['case']==r.case and q['group'] not in ('normal' if r.view=='sector'else 'sector',)]
        def active(a,s):
            return min([v for v in cur if v['arm']==a and v['scope']==s],key=lambda z:float(z['blocks']))
        h=active('H','complete')
        a=active('R','complete')
        l=active('R','locked')
        t0=active('H','window')
        t1=active('R','window')
        for i,j,y in [(h,a,r.loss),(l,a,r.opCost),(l,h,r.postBenefit),(t1,t0,r.RminusH_window)]:
            assert capacity_delta(i,j)==y
        assert abs(r.loss+r.postBenefit-r.opCost)<1.e-8
        for k,t in [('loss',r.loss),('opCost',r.opCost),('postBenefit',r.postBenefit),('windowBenefit',r.RminusH_window)]:
            match=d.loc[(d.case==r.case)&(d.effect==k)&(d['mode']=='fixed')].iloc[0]
            assert match.bufferedLo<=match.jointLo<=t<=match.jointHi<=match.bufferedHi,(r.case,k,t,match)
    g=dest/'engineering'
    portable=read(dest/'extremes/registration_independent.csv')
    for item in portable.itertuples():
        if item.prior=='open' and item.case.startswith('D'):
            q=w.loc[(w.case==item.case)&(w['view']==item.view)].iloc[0]
            assert item.loH<=q.H_complete<=item.hiH
            assert item.loR<=q.R_complete<=item.hiR
    assert len(read(g/'span_records.csv'))==342 and len(read(g/'span_summary.csv'))==7
    gauge=read(dest/'extremes/three_gauges.csv')
    assert len(gauge)==5 and set(gauge.case)=={'full','fine','tight','coupled','slip'} and gauge.maximumError.max()<1.e-9
    studs=read(dest/'extremes/stud_components.csv')
    assert len(studs)==16 and studs.stud.nunique()==12
    assert (studs.residualAxial.abs()<studs.toleranceAxial).all() and (studs.residualFlexural.abs()<studs.toleranceFlexural).all()
    extreme=read(dest/'extremes/peak_limits.csv')
    for j in w.itertuples():
        bound=extreme.loc[(extreme.case==j.case)&(extreme['view']==j.view)]
        assert len(bound)==2
        for item in bound.itertuples():
            assert item.lowerH<=j.H_complete<=item.priorHi+1.e-7
            assert item.lowerR<=j.R_complete<=item.upperRwithPeak+1.e-7
            assert item.lossFloor-1.e-7<=j.loss<=item.lossCeiling+1.e-7
    for tag in ('full','fine','closed','tight','coupled','slip'):
        e=rows(dest/'bounds'/(tag+'_onsets.csv'))
        assert len(e)==24
        for r in e:
            if r['localAge']:assert float(r['onsetLo'])<=float(r['localAge'])<=float(r['onsetHi'])
    assert len(read(g/'fibre_test.csv'))==28
    assert len(read(g/'fibre_series.csv'))==2268
    z0=read(g/'density_components.csv')
    assert len(z0)==9 and np.allclose(z0.difference,z0[['coarseSteps','commonNodes','sampling','denseSteps']].sum(axis=1),rtol=1.e-10,atol=1.e-15)
    z1=read(g/'density_models.csv')
    assert len(z1)==8 and set(z1.n)=={64,81}
    z2=read(g/'density_stresses.csv')
    assert len(z2)==214
    for arm in ('H','R'):
        tr=z2.loc[(z2.arm==arm)&(z2.knots==81)]
        assert np.all(tr.computedMPa==tr.denseMPa)
        for x0 in z1.loc[(z1.arm==arm)].itertuples():
            s0=tr if x0.region=='all' else tr.loc[~tr['sample'].isin(z2.loc[(z2.arm==arm)&(z2.knots==17),'sample'])]
            err=s0[x0.model+'MPa']-s0.denseMPa
            assert len(err)==x0.n and np.max(abs(err))==x0.maxMPa
            assert abs(np.sqrt(np.mean(err*err))-x0.rmsMPa)<1.e-11
    assert len(read(g/'density_directions.csv'))==30
    solids=rows(g/'solid_map.csv')
    for layout,bad in [('base',66),('interior',0)]:
        u=[r for r in solids if r['layout']==layout]
        assert sum(int(r['copies'])*int(r['unique']) for r in u)==410618
        assert sum(int(r['copies'])*int(r['negative']) for r in u)==bad
        assert all(float(r['centreScaled'])>0 and float(r['positiveDetFloor'])>0 for r in u)
    support=rows(g/'unchanged_support.csv')
    assert len(support)==7 and all(int(q['intersect'])==0 for q in support)
    f=read(g/'record_fits.csv')
    assert len(f)==14 and (f.fitKnots==102).all()
    x=read(g/'record_error.csv')
    inner=read(g/'record_inner.csv')
    assert len(inner)==420 and (inner.fitClasses==5).all()
    assert len(x)==70 and (x.damageUpper>=x.observedDamage).all()
    for i in x.itertuples():
        k=inner.loc[(inner.case==i.case)&(inner.model==i.model)&(inner.group==i.group)]
        assert len(k)==k.innerClass.nunique()==6 and i.case not in set(k.innerClass)
        assert k.errorMPa.max()==i.innerMPa
    extra=dest/'challenge'
    geo=read(g/'leverage.csv')
    allpoints=read(g/'all_vertices.csv')
    scope=allpoints.loc[allpoints['case']=='D4x']
    assert len(geo)==342 and len(scope)==17
    worst=geo.loc[geo.maximum.idxmax()]
    assert worst.member==scope.record.iloc[0]and worst.member not in set(allpoints.loc[allpoints['case']!='D4x','record'])
    assert worst.maximum==read(g/'leverage_window.csv').leverage.max()
    chk=read(extra/'projection_errors.csv')
    assert len(chk)==10 and np.allclose(chk.combinedMPa,np.maximum(chk.testMPa,chk.sevenMPa))
    uniform=read(extra/'uniform_limits.csv')
    assert len(uniform)==4104 and ((uniform.factor>1)==(uniform.ratio<1)).all()
    assert ((uniform.factor>2)==(uniform.twiceRatio<1)).all()
    margin=read(extra/'window_differences.csv')
    ref=read(extra/'window_limits.csv')
    for q in margin.itertuples():
        assert q.jointLo<=q.jointHi
        if q.mode=='quantized':
            col='RminusH_window' if q.effect=='windowBenefit'else q.effect
            assert np.all(ref[col]>=q.bufferedLo) and np.all(ref[col]<=q.bufferedHi)
    from spectrum import verify as spectra
    spectra(source,g)
    import mixture,continuation_check
    from common_limit import verify as verify_limit
    from matched_horizons import validate as check_matched
    verify_limit(dest/'bounds',dest/'actions')
    check_matched(g)
    mixture.validate(g)
    continuation_check.validate(g)
    sequences=read(g/'return_paths.csv')
    assert len(sequences)==2 and set(sequences.arm)==set('HR')
    errors=read(g/'return_errors.csv')
    assert len(errors)>=8 and errors.peak.min()>=0.
    spec=read(g/'spectrum_limits.csv')
    assert len(spec)==342*2*2*3
    assert ((spec.factor>1)==(spec.observed<1)).all()
    assert ((spec.factor>2)==(spec.twice<1)).all()
    caps=read(g/'record_capacities.csv');ind=read(g/'record_indicators.csv')
    assert len(caps)==342*5*3*2 and len(ind)==342*2*3*2
    assert (caps.allowedByVariationMPa>=caps.allowedByCountMPa-1.e-10).all()
    assert (caps.atObserved<=caps.countBound).all()
    assert (ind.countFactor<=ind.factor+1.e-10).all()
    assert ((ind.factor>1)==(ind.observedRatio<1)).all() and ((ind.factor>2)==(ind.twiceRatio<1)).all()
    for h in ('normal','sector'):
        p=caps[caps.group!=('normal'if h=='sector'else 'sector')]
        idx=['member','n','model']
        q=ind[ind['view']==h].set_index(idx).sort_index()
        y=p.assign(X=p.atObserved/p.reserve,Y=p.innerBound/p.reserve).groupby(idx,sort=True).agg({'factor':'min','allowedByVariationMPa':'min','X':'max','Y':'max'})
        assert np.allclose(q[['factor','tolerableMPa','observedRatio','innerRatio']],y,rtol=1.e-11,atol=1.e-12)
    with TemporaryDirectory(dir=work)as tmp:
        order=[r['job'] for r in rows(dest/'response/equilibrium_envelope.csv')]
        assert len(set(order))==len(order)==39
        from transfer_basis import identify
        expected,recovered=identify(source,rows(g/'influence.csv'))
        assert len(expected)==len(rows(g/'load_coefficients.csv'))==35
        for i,j in zip(recovered,rows(g/'recovered_influence.csv')):
            assert i['region']==j['region'] and i['dof']==j['dof']
            assert float(i['per_q'])==float(j['per_q'])
        for i,j in zip(expected,rows(g/'load_coefficients.csv')):
            assert str(i['member'])==j['member'] and i['case']==j['case'] and i['channel']==j['channel']
            assert abs(float(i['derived'])-float(j['derived']))<1.e-7
        assert sum(t['rel_difference']>1.e-7 for t in expected)==3
        from mesh_window import verify as verify_window
        assert verify_window(source,g)==45
        for item in rows(g/'mesh_window_summary.csv'):
            assert float(item['lossLo'])<=float(item['lossHi'])
            assert float(item['lossLo'])==float(item['HLo'])-float(item['RHi'])
            assert float(item['lossHi'])==float(item['HHi'])-float(item['RLo'])
            if item['mesh']=='full':
                q=rows(g/'window_enclosures.csv')
                for arm in ('H','R'):
                    y,=[e for e in q if e['case']=='D2'and e['mode']==item['mode']and e['arm']==arm]
                    assert abs(float(y['lower'])-float(item[arm+'Lo']))<2.e-7
                    assert abs(float(y['upper'])-float(item[arm+'Hi']))<2.e-7
        from iteration import verify
        verify(source,Path(tmp),order)
        assert read(Path(tmp)/'residuals.csv').equals(read(dest/'response/residuals.csv'))
        balance(source,g,g/'all_vertices.csv',Path(tmp),order)
        q=read(Path(tmp)/'equilibrium.csv');v=read(dest/'response/equilibrium.csv')
        assert q.shape==v.shape
        assert np.all(q[['job','step','inc']]==v[['job','step','inc']])
        for k in ('forceRatio','momentRatio','artificialRatio'):assert np.allclose(q[k],v[k],atol=1.e-12,rtol=1.e-10)
    print('Records',len(s),len(obs),len(w),len(q),flush=True)
if __name__=='__main__':
    for tag in sys.argv[3:]:point_test(Path(sys.argv[1]),Path(sys.argv[2])/(tag+'_actions.csv'),tag)
