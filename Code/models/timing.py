from pathlib import Path
import sys,math,json
import numpy as np
from response import rows
from recover import table
from range_enclosure import combine,paired,bound,section_labels
def extended(base,tag,where):
    from range_enclosure import search
    u=search(base,'full' if tag=='closed' else tag,['side','sector'],19,closed=tag=='closed',extra=list(range(1500,43500,1500)))
    table(where/(tag+'_anchors.csv'),[r for r in u if r['n']>0])
def caps(base,tag,where):
    case='full' if tag=='closed' else tag
    V,names=paired(base,case)
    labs=section_labels(base,names)
    cs=json.loads((base/'intervention/kk_pair/sn/curves.json').read_bytes())
    source=rows(where/(tag+'_populations.csv'))
    anchors=rows(where/(tag+'_anchors.csv'))
    source.extend(anchors)
    def entry(key,pop,m,n=-1):
        match=[r for r in source if r['key']==key and r['group']==pop and r['mode']==(m if pop not in ('normal','sector') else 'fixed') and int(r['n'])==n]
        assert len(match)==1
        return match[0]
    def e(key,pop,m,n=-1,how='low'):
        return float(entry(key,pop,m,n)[how])
    modes=['fixed','quantized'];idset=['normal','sector']
    known=sorted({int(r['n'])for r in source if int(r['n'])>=0})
    memo={}
    def line(r,key):
        pop=r['group'];name=r['sample'];mode=r['mode']
        code=(name,r['angle'],mode,key)
        kind='DNV' if pop in ('normal','sector') else 'side' if pop=='side' else 'main'
        if code not in memo:
            if kind not in memo:memo[kind]=combine(V,kind)
            values,noise=memo[kind]
            curve=cs['weld' if kind=='DNV' else kind+'_W3']
            sta=np.array([labs[kind].index(name)])
            az=np.array([float(r['angle'])])
            parts=[bound(mat,sta,az,0.,curve,noise if j==0 and kind!='DNV' else None,j==0 and tag=='closed') for j,mat in enumerate(values)]
            p,h,b,u=[w[int(j==0 and mode=='quantized'),0,0] for j,w in enumerate(parts)]
            if key=='H':b=u=h
            assert u>0.
            memo[code]=(1.+(1.-b)/u,p/u)
        return memo[code]
    boxes=[];rat=[];equiv=[]
    upperBound=math.ceil(e('prior','04','quantized',how='high'))
    times=[n for n in known if n<=upperBound]
    if times[-1]<upperBound:times.append(upperBound)
    def endpoints(view,mode,k,n):
        eligible=['other','side',view]
        x=max(r for r in known if r<=n)
        low=[];support={}
        for g in eligible:
            end=e(k+'end',g,mode)
            assert end>n
            if 0<x<43500 and g not in ('side','sector'):
                z=(1.-x/43500.)*e(k,g,mode,0)+(x/43500.)*e(k,g,mode,43500)
                pick=0
            else:
                z=e(k,g,mode,x)
                pick=x
            low.append(1.+(z-1.)*((end-n)/(end-x)))
            support[g]=line(entry(k,g,mode,pick),k)
        return min(low),[support[g]for g in eligible]
    for mode in modes:
        for view in idset:
            terms={};edges={}
            for k in ('H','R'):
                anchor=[];ll=[]
                for t in times:
                    low,planes=endpoints(view,mode,k,t)
                    anchor.extend(planes);ll.append(low)
                terms[k]=np.array(ll)
                edges[k]=np.array([[i-t*s for t in times] for i,s in anchor])
                assert (edges[k]>=terms[k]*(1.-1.e-10)).all()
                assert e(k,'04',mode,0)>edges[k][:,0].min()
            lim=e('Rend','04',mode,how='high')
            end=max(j for j in range(len(times))if times[j]<lim)+1
            assert times[end] in known
            tin=times[end-1];survive=e('Hend','04',mode)
            assert survive>lim
            margin=1.+(e('H','04',mode,tin)-1.)*(survive-lim)/(survive-tin)-edges['H'][:,end-1].min()
            for k in [times.index(43500)]+list(range(times.index(43500)+1,end)):
                assert e('H','04',mode,times[k])>edges['H'][:,k-1 if times[k]!=43500 else 0].min()
            summaries=[]
            for j in range(len(times)-1):
                tr=slice(j,j+2)
                lo=np.max(np.min(terms['R'][tr]/edges['H'][:,tr],axis=1))
                up=np.min(np.max(edges['R'][:,tr]/terms['H'][tr],axis=1))
                lo-=2.e-11;up+=2.e-11
                assert lo<=up,(lo,up)
                row=dict(case=tag,mode=mode,view=view,n0=times[j],n1=times[j+1],capRatioLo=lo,capRatioHi=up,
                         capHLo=terms['H'][j+1],capHHi=edges['H'][:,j].min(),capRLo=terms['R'][j+1],capRHi=edges['R'][:,j].min())
                rat.append(row);summaries.append(row)
            lo=min(t['capRatioLo']for t in summaries);hi=max(t['capRatioHi']for t in summaries)
            print(tag,mode,view,(lo-1)*1.e6,(hi-1)*1.e6,flush=True)
            assert .998<lo<hi<1.002
            a=43968 if tag=='closed' else 44519
            t=times.index(a)
            floor={k:terms[k][-1] for k in ('H','R')}
            ceiling={k:min(edges[k][:,t]) for k in ('H','R')}
            L=min(e(k+'end',g,mode) for k in 'HR' for g in ['other','side',view])
            peak=max(min(edges[k][:,0]) for k in 'HR')
            slope=peak/(L-upperBound)
            minSlope=(min(e(k,'04',mode,0)for k in 'HR')-peak)/upperBound
            assert minSlope>slope
            for name,dest,old,g in [('loss','R','H',1.),('switch','R','R',1.),('CR10','R','R',1.1),('CH10','H','R',1.1),('VH10','H','H',1.1),('heldSwitch','H','H',1.)]:
                j0=times.index(43500)
                assert e(dest,'04',mode,43500)>min(edges[old][:,0])/g
                for j in range(j0+1,t+1):
                    assert e(dest,'04',mode,times[j])>min(edges[old][:,j-1])/g
                boxes.append(dict(case=tag,mode=mode,view=view,threshold=name,arm=dest,cap=old,ratio=g,nLo=a,nHi=upperBound,
                          Dlo=floor[old]/g,Dhi=ceiling[old]/g,refSlope=slope,targetSlope=minSlope,capRatioLo=lo,capRatioHi=hi,heldSeparation=margin))
    return boxes,rat,V,cs
def invert(boxes,V,cs,depth=19):
    coef,err=combine(V,'main')
    labels=['fixed','quantized']
    closed=boxes[0]['case']=='closed'
    angle=np.arange(-178.75,180,2.5)
    sta=np.repeat(np.arange(30,40),len(angle));a=np.tile(angle,10);half=1.25
    hi=np.full(len(boxes),np.inf)
    active=np.zeros(len(boxes));centre=active.copy()
    for level in range(depth+1):
        take=np.zeros(len(a),dtype=bool)
        lo=hi.copy()
        for k in range(0,len(a),6500):
            r=slice(k,k+6500)
            p,h,b,u=[bound(q,sta[r],a[r],half,cs['main_W3'],err if j==0 else None,j==0 and closed) for j,q in enumerate(coef)]
            for j,z in enumerate(boxes):
                small,large=p[labels.index(z['mode'])]
                B,U=(h[0],h[0]) if z['arm']=='H' else (b[0],u[0])
                L=1.-B[1]-(z['Dhi']-1.)*U[1]
                H=1.-B[0]-(z['Dlo']-1.)*U[0]
                assert L.min()>0.
                with np.errstate(divide='ignore'):
                    f=L/large;g=H/small
                lo[j]=min(lo[j],f.min())
                ix=g.argmin()
                if hi[j]>g[ix]:
                    hi[j]=g[ix];active[j]=sta[r][ix]+1;centre[j]=a[r][ix]
                take[r]|=(f<=hi[j])
        if level==depth:break
        half*=.5;a=(a[take,None]+np.array([-half,half])).ravel();sta=np.repeat(sta[take],2)
    for j,z in enumerate(boxes):
        assert z['nLo']<lo[j]<=hi[j]<z['nHi'],(z,lo[j],hi[j])
        z.update(onsetLo=lo[j]-1.e-8,onsetHi=hi[j]+1.e-8,section=int(active[j]),angle=centre[j])
def run(base,where,events,*tags):
    for tag in tags:
        extended(base,tag,where)
        z,r,V,c=caps(base,tag,where)
        invert(z,V,c)
        group=[x for x in rows(events/(tag+'_boundaries.csv')) if x['rule']=='finite' and x['curve']=='W3' and float(x['local'])==.0001]
        for t in z:
            rule=dict(loss='RHbelow_left',switch='R_to04',CR10='CR10_left',CH10='CH10_left',VH10='VH10_left',heldSwitch='H_to04')[t['threshold']]
            ref=next(x[rule] for x in group if x['view']==t['view'])
            if t['threshold']=='loss' and t['capRatioLo']<=1.:
                t['threshold']='targetAgainstHeldCap'
                t['localAge']=''
                continue
            assert t['onsetLo']<=float(ref)<=t['onsetHi'],(t,ref)
            t['localAge']=ref
        table(where/(tag+'_cap_ratio.csv'),r)
        table(where/(tag+'_onsets.csv'),z)
if __name__=='__main__':run(*[Path(k) for k in sys.argv[1:4]],*sys.argv[4:])
