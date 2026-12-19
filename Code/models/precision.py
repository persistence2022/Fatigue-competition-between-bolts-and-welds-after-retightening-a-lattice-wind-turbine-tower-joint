from pathlib import Path
import numpy as np
import sys,json
from probe_fields import paired,rows,table
from mechanics import components
from paths import amplitude
from range_enclosure import coefficients,quantization
from recover import stress,cycles
def measure(base,events,destination,tags):
    destination.mkdir(exist_ok=True,parents=True)
    curves=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    summary=[]
    changes=[]
    pathways=[]
    jumps=[]
    record=[]
    error=[]
    digits=(0.,5.,10.,20.,30.,50.,100.,250.,500.,1000.,10000.)
    for tag in tags:
        V,names=paired(base,tag)
        d=rows(events/(tag+'_actions.csv'))
        ends=rows(events/(tag+'_boundaries.csv'))
        f=[x for x in d if x['curve']=='W3' and x['rule']=='finite' and float(x['local'])==.0001]
        th=V[0]['DNV_thickness']
        for pop,sector in [('main','main'),('side','side'),('DNV','sector')]:
            for j,arm in [(1,'H'),(3,'R')]:
                u=V[j]['DNV'] if pop=='DNV' else V[j]['beam'][:,:240] if pop=='main' else V[j]['beam'][:,240:]
                scale=np.maximum(1.,th/25.)**.2 if pop=='DNV' else 1.
                cutoff=curves['weld' if pop=='DNV' else pop+'_W3']['lower_range_MPa'][0]
                extent=amplitude(u,pop,sector)[0]
                peak=np.max(extent*scale)
                assert (1+max(digits)*1.e-6)*peak<cutoff
                record.append(dict(case=tag,population=pop,arm=arm,rangeMax=peak,knee=cutoff,maxFraction=peak/cutoff))
        for x in f:
            if not x['H'] or not x['R']:continue
            n=int(x['n'])
            h=float(x['H']);r=float(x['R'])
            for ppm in digits:
                e=ppm*1.e-6
                lower=(1+(r-1)/(1+e)**5)/(1+(h-1)/(1-e)**5)
                upper=(1+(r-1)/(1-e)**5)/(1+(h-1)/(1+e)**5)
                q=((r-1)/(h-1))**.2
                sign=(q-1)/(q+1)
                t=(1+(r-1)/(1+sign)**5)/(1+(h-1)/(1-sign)**5)
                assert abs(t-1.)<2.e-14
                assert lower<=r/h<=upper
                assert (lower<=1.<=upper)==(abs(sign)<=e)
                summary.append(dict(case=tag,view=x['view'],n=n,H=h,R=r,change_ppm=(r/h-1.)*1e6,break_ppm=sign*1e6,error_ppm=ppm,ratioLo=lower,ratioHi=upper))
        for x in ends:
            if x['curve']!='W3' or float(x['local'])!=.0001:continue
            a=float(x['prior_end'])
            changes.append(dict(case=tag,rule=x['rule'],view=x['view'],prior=a,
                endR=float(x['R_end']),endH=float(x['H_end']),switchR=x['R_to04'],switchH=x['H_to04'],
                reserveEndR_ppm=(1-float(x['R_end'])/a)*1.e6,
                reserveSwitch_ppm=(1-float(x['R_to04'])/a)*1.e6 if x['R_to04'] else None,
                reserveAtLoss_ppm=(1-float(x['RHbelow_left'])/a)*1.e6 if x['RHbelow_left'] else None,
                reserveEndH_ppm=(1-float(x['H_end'])/a)*1.e6,
                lossWidth=float(x['RHbelow_right'])-float(x['RHbelow_left']) if x['RHbelow_left'] else 0.))
        for pop,idx,angle,point in [('side',589,57.097,'S59/590'),('main',39,-141.4157,'M04/40'),('DNV',names.index(['TC1-18',0]),-21.466,'TC1-18/0')]:
            def point_data(s):
                if pop=='DNV':return s[pop][:,idx]
                return s['beam'][:,idx+(240 if pop=='side' else 0)]
            p,h,a,r=[point_data(s) for s in V]
            theta=np.deg2rad(angle)
            curve=curves['weld' if pop=='DNV'else pop+'_W3']
            aa=[]
            for arm,b in [('H',h),('R',r)]:
                axial,other=components(b,pop,angle)
                s=axial+other
                im,ij=int(np.argmax(s)),int(np.argmin(s))
                sig=np.ptp(s)
                scale=max(1.,th[idx]/25.)**.2 if pop=='DNV' else 1.
                du=cycles(s[:,None]*scale,[curve])[0,0]
                err=0.
                if pop!='DNV':
                    err=np.max(quantization(b[:,None].astype('f4').astype('f8'),pop))*2.
                aa.append([sig,axial[im]-axial[ij],other[im]-other[ij],du,err])
                pathways.append(dict(case=tag,point=point,arm=arm,angle=angle,maximum=im,minimum=ij,rangeMPa=sig,contribution1=aa[-1][1],contribution2=aa[-1][2],rate=du,floatPaddingMPa=err))
            d0,d1,d2,_,_=np.subtract(aa[1],aa[0])
            assert abs(d0-d1-d2)<1e-10
            error.append(dict(case=tag,point=point,angle=angle,rangeH=aa[0][0],rangeR=aa[1][0],delta=d0,delta1=d1,delta2=d2,repeatDamageRatio=aa[1][3]/aa[0][3],
                              boundMPa=(aa[0][4]+aa[1][4])if pop!='DNV' else None))
        if tag=='single':continue
        h=dict(np.load(base/'response/hold.npz'))
        if tag=='full':
            for job,case,name in [('hold','kkAB',24),('retighten','kkRplus',13)]:
                from response import index
                ix,iw,k=index(base)
                x=np.load(base/'intervention/kk_pair'/(case+'_fields.npz'))
                y=np.load(base/'response'/(job+'.npz'))
                beam=x['beam'][:name,ix][:,:,[0,3,4]]
                weld=x['weld'][:name,iw]
                for what,archive,field in [('beam',beam,y['beam']),('weld',weld,y['DNV'])]:
                    assert archive.shape==field.shape
                    dev=np.abs(field-archive)
                    neq=0
                    if what=='beam':
                        neq=int(np.sum(field.astype('f4')!=archive))
                        assert neq==0
                    jumps.append(dict(job=job,channel=what,count=dev.size,absoluteMax=dev.max(),rms=np.mean(dev**2)**.5,roundMismatch=neq if what=='beam' else None))
    for name,results in [('precision',summary),('reserves',changes),('range_differences',error),('slope_domain',record),('point_projections',pathways),('output_format',jumps)]:
        table(destination/(name+'.csv'),results)
if __name__=='__main__':measure(*[Path(s)for s in sys.argv[1:4]],sys.argv[4:])
