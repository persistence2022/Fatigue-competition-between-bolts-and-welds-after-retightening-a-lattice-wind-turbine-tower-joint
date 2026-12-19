from pathlib import Path
import sys,json,math
import pandas as pd
import numpy as np
from recover import table
def read(p):
    return pd.read_csv(p,float_precision='round_trip',keep_default_na=False)
def maxrel(x,y):
    return float(np.abs(x-y).div(np.maximum(1.,np.abs(y))).max())
def compare(work,out,complete=True):
    out.mkdir(exist_ok=True,parents=True)
    rows=[];detail=[];angular=[];pre=[];switches=[];locations=[]
    srckeys=['old','future','bolt','weld','view','kind','radius']
    keep=srckeys+['x','n','keep0','side','toe','lower','upper','status','onlyTarget','allKnown','viableTargets','runnerUpUpper','priorPeakWorstLoss']
    sensors=['old','future','x','radius','centre','target','none','targetOnly','bestOne','oneId','allKnown','minSensors']
    def gather(path):
        d=read(path/'results/decision.csv')
        sc=read(path/'results/sensor_budget.csv')
        target=read(path/'analysis/target_selection/target_opportunity.csv')
        g=d.kind=='grid'
        assert len(d)==20224 and g.sum()==len(target)==20160 and len(sc)==20736
        assert d[g][srckeys[:5]+['x','radius']].reset_index(drop=True).equals(target[srckeys[:5]+['x','radius']])
        for k in ['viableTargets','runnerUpUpper','priorPeakWorstLoss']:
            d.loc[g,k]=target[k].to_numpy()
        return d[keep],sc[sensors]
    def direct(s):
        return read(work/('direct'+s)/'screen_direct.csv')[keep],read(work/('slots'+s)/'sensor_direct.csv')[sensors]
    def consistent(x,y):
        assert x.shape==y.shape
        for key in srckeys:assert np.all(x[key]==y[key])
        assert np.allclose(x[x.kind=='grid'].x,y[y.kind=='grid'].x,rtol=1.e-12,atol=0.)
        assert np.allclose(x[x.kind=='absolute'].n,y[y.kind=='absolute'].n,rtol=1.e-12,atol=0.)
    def match(s,t):
        assert s.shape==t.shape and np.all(s[sensors[:5]]==t[sensors[:5]])
    a,b=direct('')
    p,q=gather(work/'combined1')
    consistent(a,p);match(b,q)
    sel=a.kind=='grid'
    for k in keep[len(srckeys):]:assert maxrel(a.loc[sel,k],p.loc[sel,k])<1.e-10,k
    for k in sensors[5:]:assert maxrel(b[k],q[k])<1.e-10,k
    if complete:
        left=read(work/'combined1/results/reading_locations.csv');right=read(work/'slots/reading_locations.csv')
        assert left.shape==right.shape and left.shape==(144,35)
        assert np.all(left==right)
        fine,fs=direct('025')
    else:fine,fs=a,b
    modes=[(2.5,2.5,'combined50'),(.05,2.5,'fixed_reports'),(.25,.25,'combined5'),(.1,.1,'combined2'),(.05,.05,'combined1')]
    if complete:modes.append((.025,.025,'dense'))
    for mat,reg,pth in modes:
        if pth=='dense':d,s=fine,fs
        else:
            path=work/pth
            if not path.is_dir() and pth=='fixed_reports':path=work
            if not complete and not (path/'analysis/target_selection/target_opportunity.csv').is_file():continue
            d,s=gather(path)
            root=read(path/'results/robust_onset.csv')
            for r in root[(root.tau==1.1)&(root.radius==180)].itertuples():
                end=r.windowBlocks/(1.-r.guaranteed)
                angular.append(dict(material=mat,shift=reg,weld=r.weld,limit=end,possible=r.possible*end,guaranteed=r.guaranteed*end,
                                    width=r.windowBlocks,integers=math.ceil(end)-1-math.floor(r.guaranteed*end)))
        consistent(fine,d);match(s,fs)
        grid=d[sel];w=fine[sel]
        rec=dict(material=mat,shift=reg,guaranteed=sum(grid.status==1),unresolved=sum(grid.status==0),excluded=sum(grid.status==-1),
                 relN=maxrel(grid.n,w.n),relLower=maxrel(grid.lower,w.lower),relUpper=maxrel(grid.upper,w.upper),statusChanged=sum(grid.status!=w.status),
                 diffReports=sum(s.minSensors!=fs.minSensors),changedTarget=sum(s.target!=fs.target),changedSingleton=sum(s.oneId!=fs.oneId),relReports=maxrel(s.allKnown,fs.allKnown),
                 changeEligible=sum(grid.viableTargets!=w.viableTargets),absRegret=max(abs(grid.runnerUpUpper-w.runnerUpUpper)),
                 maxRegret=grid.runnerUpUpper.max()-1,maxPeakRegret=grid.priorPeakWorstLoss.max(),success=sum(s.minSensors>=0),
                 none=sum(s.minSensors==0),single=sum(s.minSensors==1),multiple=sum(s.minSensors>1),seven=sum(s.minSensors==7))
        rows.append(rec)
        for r in grid.loc[(grid.x==.995)&(grid.radius==45.)&(grid.bolt=='W3')&(grid['view']=='normal')&(((grid.old=='L0')&(grid.future=='H0')&(grid.weld=='DNV'))|((grid.old=='L1')&(grid.future=='H1')&(grid.weld=='IIW')))].itertuples():
            switches.append(dict(material=mat,shift=reg,old=r.old,future=r.future,bolt=r.bolt,weld=r.weld,view=r.view,x=r.x,radius=r.radius,lower=r.lower,upper=r.upper,status=r.status))
        for r in s.loc[(s.minSensors!=fs.minSensors)|(s.target!=fs.target)|(s.oneId!=fs.oneId)].itertuples():
            z=fs.loc[r.Index]
            locations.append(dict(material=mat,shift=reg,old=r.old,future=r.future,x=r.x,centre=r.centre,radius=r.radius,minReadings=r.minSensors,location=r.oneId,refReadings=z.minSensors,refLocation=z.oneId,ratio=r.allKnown,refRatio=z.allKnown))
        for r in d.loc[(d.status!=fine.status)&sel].itertuples():
            z=fine.loc[r.Index]
            detail.append(dict(material=mat,shift=reg,old=r.old,future=r.future,bolt=r.bolt,weld=r.weld,view=r.view,x=r.x,radius=r.radius,lower=r.lower,upper=r.upper,status=r.status,referenceLower=z.lower,referenceUpper=z.upper,referenceStatus=z.status))
        print(rec,flush=True)
        for r in grid[grid.x>.0].groupby(['old','bolt','weld','view']):
            (old,bolt,weld,view),sb=r
            x=(sb.n/sb.x)
            assert abs(x.max()-x.min())<1.e-6
            pre.append(dict(material=mat,shift=reg,old=old,bolt=bolt,weld=weld,view=view,limit=np.median(x)))
    for stem,values in [('screen_convergence',rows),('registration',switches),('reading_changes',locations),('switches',detail),('onset_convergence',angular),('prior_limits',pre)]:
        if values:table(out/(stem+'.csv'),values)
if __name__=='__main__':compare(*[Path(p) for p in sys.argv[1:3]],len(sys.argv)==3)
