from pathlib import Path
import json, math
BASE=Path(__file__).resolve().parent
ink='172F40';body='273F4D';muted='48606E';guide='A4B7BF';grid='C6D6DD'
blue='0072B2';orange='D55E00';green='00866B';white='FFFFFF';frost='F2F7FA';ice='E3F1F9'
def start(id,width,height):
 global scene
 scene={'figure':id,'width_pt':width,'height_pt':height,'units':'PowerPoint points','groups':[]}
def group(name):
 global objects
 objects=[];scene['groups'].append({'name':name,'objects':objects})
def obj(kind,**kw):
 objects.append({'type':kind,**kw})
def save():
 for g in scene['groups']:
  for i,o in enumerate(g['objects'],1):
   o['name']=g['name']+' '+str(i).zfill(2)
   for k,v in o.items():
    if isinstance(v,float):o[k]=round(v,4)
 (BASE/('Figure_'+str(scene['figure'])+'_drawing.json')).write_text(json.dumps(scene,ensure_ascii=False,indent=1),'utf8')
def text(x,y,w,h,s,size=19,color=body,bold=False,align=1):
 obj('text',x=x,y=y,w=w,h=h,text=s,size=size,color=color,bold=bool(bold),align=align)
def shape(kind,x,y,w,h,fill='none',stroke='none',lw=1.4,rot=0):
 obj('shape',geometry=kind,x=x,y=y,w=w,h=h,fill=fill,stroke=stroke,lw=lw,rotation=rot)
def circle(x,y,r,fill='none',stroke='none',lw=1.5):
 shape('oval',x-r,y-r,2*r,2*r,fill,stroke,lw)
def line(x1,y1,x2,y2,color=body,lw=1.6,arrow=0,dash=False):
 obj('connector',x=x1,y=y1,x2=x2,y2=y2,stroke=color,lw=lw,arrow=arrow,dash=dash)
def ring(x,y,r,angle):
 a=math.radians(angle);return x+r*math.cos(a),y-r*math.sin(a)
import argparse,csv
from copy import deepcopy
from lxml import etree as ET
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR,PP_ALIGN
from pptx.util import Pt
from pptx.dml.color import RGBColor
from pptx.oxml.ns import qn
from pptx.oxml.xmlchemy import OxmlElement

args=argparse.ArgumentParser()
args.add_argument('--data',type=Path,required=True,help='Prepared study tree or directory with Inputs and Derived')
base=args.parse_args().data.resolve()
def source(rel):
 for root in [base,base/'Inputs',base/'Derived']:
    if (root/rel).is_file():return root/rel
 raise FileNotFoundError(rel)
def table(rel):
 with source(rel).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
bolts=table('graphics/Figure_2/main_bolt_centres.csv')
q=[float(z['q'])for z in table('intervention/kk_pair/paired_probe.csv')if int(z['cycle'])==1]
assert q==[0,.125,.25,.125,0,-.125,-.25,-.125,0]
a=table('results/section40.csv')
phi=[float(z['phi'])for z in a]
assert phi==[-180+2.5*i for i in range(144)]
rates=[]
for key in ['prior','future']:
 vals=[float(k[key])for k in a]
 rates.append([v/max(vals)for v in vals])
assert [phi[r.index(1)]for r in rates]==[-142.5,-140.]
gain=[z for z in table('results/overlap.csv')if float(z['n'])==43500 and z['weld']=='DNV_normal']
assert [float(z['phi'])for z in gain]==phi
values=[100*(float(z['gain'])-1)for z in gain]
assert sum(k>10 for k in values)==34
rows=table('results/reading_locations.csv')
assert len(rows)==144 and {r['old']for r in rows}=={'W225','L0','L1'}
counts=[sum(int(r['bolt03'])for r in rows),sum(int(r['bolt04'if r['old']=='W225'else'bolt03'])for r in rows),sum(int(r['reportWise'])for r in rows)]
assert counts==[3884,5660,6200]
targets=sorted((float(r['upper']),int(r['bolt']),float(r['opportunityLoss']))for r in table('analysis/target_selection/action_bounds.csv')if r['old']==r['future']=='W225'and float(r['radius'])==180 and float(r['x'])==.95)[::-1]
assert len(targets)==24 and [t[1]for t in targets[:3]]==[4,21,20] and abs(targets[0][2]-targets[1][0]+1)<1e-10
assert len(bolts)==24 and {z['bolt_id'][-2:]for z in bolts if z['weak_sector']=='True'}=={'03','04','05','19','20','21'}
blue='0072B2';green='007C66';orange='C55409';violet='7545A0'
ink='122F47';muted='405D72';light='B8CBD9';sky='D9ECF5';slate='586776'
start(1,1080,984)
deck=Presentation();deck.slide_width=Pt(1080);deck.slide_height=Pt(984)
deck.core_properties.title='From tower loading to fatigue intervention decisions'
deck.core_properties.author=deck.core_properties.last_modified_by=deck.core_properties.comments=''
sh=deck.slides.add_slide(deck.slide_layouts[6]).shapes
src=Presentation(source('graphics/Figure_1/Engineering_vectors.pptx')).slides[0]
def native(item,key):
 item.name=key
 obj('native',key=key)
def detail(index,key,x,y,h):
 orig=src.shapes[index];geom=deepcopy(orig._element)
 assert len(orig.shapes)==[425,35][index]
 for k,t in enumerate(geom.findall('.//{*}cNvPr')):
    t.set('id',str(10+500*index+k));t.set('name',key+' path '+str(k))
 for s in geom.findall('.//{*}ln'):s.set('w','11200'if index==0 else'13200')
 sh._spTree.insert_element_before(geom,'p:extLst')
 it=sh[-1];it.left,it.top,it.width,it.height=Pt(x),Pt(y),Pt(h*orig.width/orig.height),Pt(h)
 native(it,key)
def path(key,xy,col,width=2.8,dash=False):
 xs,ys=zip(*xy);xl,yt=min(xs),min(ys);wi=max(.01,max(xs)-xl);ht=max(.01,max(ys)-yt)
 s=sh.add_shape(MSO_SHAPE.RECTANGLE,Pt(xl),Pt(yt),Pt(wi),Pt(ht))
 sp=s._element.spPr;g=OxmlElement('a:custGeom');sp.replace(sp.find(qn('a:prstGeom')),g)
 def add(pa,name,**kv):
    m=OxmlElement('a:'+name)
    for k,v in kv.items():m.set(k,str(v))
    pa.append(m);return m
 for v in ['avLst','gdLst','ahLst','cxnLst']:add(g,v)
 add(g,'rect',l='l',t='t',r='r',b='b')
 r=add(add(g,'pathLst'),'path',w=round(wi*10000),h=round(ht*10000),fill='none')
 for i,(x,y)in enumerate(xy):add(add(r,'lnTo'if i else'moveTo'),'pt',x=round((x-xl)*10000),y=round((y-yt)*10000))
 s.fill.background();s.line.color.rgb=RGBColor.from_string(col);s.line.width=Pt(width);s.shadow.inherit=False
 if dash:
    from pptx.enum.dml import MSO_LINE_DASH_STYLE
    s.line.dash_style=MSO_LINE_DASH_STYLE.DASH
 native(s,key)
def mathtext(key,x,y,w,h,chunks,pt=24,clr=ink):
 it=sh.add_textbox(Pt(x),Pt(y),Pt(w),Pt(h))
 tf=it.text_frame;tf.clear();tf.word_wrap=False;tf.auto_size=None;tf.vertical_anchor=MSO_ANCHOR.MIDDLE
 tf.margin_top=tf.margin_bottom=tf.margin_left=tf.margin_right=0
 p=tf.paragraphs[0];p.alignment=PP_ALIGN.CENTER
 p._p.append(ET.fromstring(('<a14:m xmlns:a14="http://schemas.microsoft.com/office/drawing/2010/main" xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" xmlns:m="http://schemas.openxmlformats.org/officeDocument/2006/math"><m:oMathPara><m:oMathParaPr><m:jc m:val="center"/></m:oMathParaPr><m:oMath>'+chunks.replace('@size',str(round(pt*100))).replace('@col',clr)+'</m:oMath></m:oMathPara></a14:m>').encode()))
 native(it,key)
def run(v,style='p'):
 return '<m:r><m:rPr><m:sty m:val="'+style+'"/></m:rPr><a:rPr lang="en-US" sz="@size"><a:solidFill><a:srgbClr val="@col"/></a:solidFill><a:latin typeface="Cambria Math"/></a:rPr><m:t>'+v+'</m:t></m:r>'
def sub(v):
 return '<m:sSub><m:e>'+run(v,'i')+'</m:e><m:sub>'+run('j','i')+'</m:sub></m:sSub>'
def minimum(k):
 return run('min(')+sub(k)+run(',')+sub('B')+run(')')
def title(x,y,r,letter,label):
 text(x,y,46,38,'('+letter+')',27,blue,True)
 text(x+46,y,r-x-44,38,label,26,ink,True)
 line(x,y+42,r,y+42,light,1.3);line(x,y+42,x+37,y+42,blue,3.1)
def txt(x,y,w,label,size=21,col=ink,b=False,align=2,h=29):text(x,y,w,h,label,size,col,b,align)
def arrow(x,y,x2,y2,col=blue,weight=2.7):line(x,y,x2,y2,col,weight,1)
def trace(key,seq,x,y,width,scale,col):
 pts=[(x+width*i/(len(seq)-1),y-v*scale)for i,v in enumerate(seq)]
 line(x,y,x+width,y,light,1.0)
 path(key,pts,col,3.2)
 for i in range(1,len(seq)-1):
    if seq[i] in (max(seq),min(seq)):circle(*pts[i],3.6,col,white,.7)
def rule(x,y1,y2):line(x,y1,x,y2,light,1.2)
def cell(x,y,w,h,fill):shape('rect',x,y,w,h,fill)
group('A   Structural model')
title(15,4,440,'a','Finite element joint model')
detail(0,'Wind turbine tower',20,61,170)
detail(1,'Spatial KK joint',111,66,161)
line(36,223,57,223,blue,3.6);line(57,223,87,146,muted,1.7);arrow(87,146,143,146,muted,1.9)
line(151,146,185,146,blue,3.3);arrow(185,146,256,146,blue,2.1)
cx,cy,r=344,146,79
circle(cx,cy,r,'E1ECF3',ink,1.8);circle(cx,cy,r*518/721,white,muted,1.6)
for row in bolts:
 x=cx+r*float(row['cx'])/721;y=cy-r*float(row['cy'])/721
 weak=row['weak_sector']=='True'
 circle(x,y,5.2,blue if weak else white,blue if weak else muted,1.4)
txt(288,117,112,'W225',23,blue,True)
txt(285,144,118,'Preload (kN)',19.1,ink)
txt(12,232,91,'11.7 m',20,muted,True)
txt(92,232,150,'KK joint',21,ink,True)
circle(257,246,5.2,blue,blue,1.4)
txt(269,232,69,'279.3',19.7,blue,True,1)
circle(346,246,5.2,white,muted,1.4)
txt(358,232,83,'651.7',19.7,muted,True,1)
circle(23,284,6.2,blue)
txt(36,269,123,'24 main bolts',19.5,blue,True,1)
shape('rect',176,278,12,12,orange)
txt(195,269,117,'72 side bolts',19.5,orange,True,1)
shape('triangle',312,277,15,14,green)
txt(332,269,115,'48 weld toes',19.5,green,True,1)
group('B   Matched load probes')
title(474,4,1065,'b','Load reversal and local retightening')
txt(474,53,151,'Load order',21,ink,True)
txt(664,53,218,'At baseline load',21,ink,True)
txt(896,53,168,'First probe',21,ink,True)
for row,y in enumerate((111,175,239)):
 if row==0:
    txt(477,y-15,44,'AB',22,ink,True)
    trace('Positive then negative',[0,.5,-.5,0],532,y,88,45,ink)
    line(626,y,650,y,muted,1.7);line(650,y,650,175,muted,1.7)
 elif row==2:
    txt(477,y-15,44,'BA',22,ink,True)
    trace('Negative then positive',[0,-.5,.5,0],532,y,88,45,ink)
    line(626,y,650,y,muted,1.7)
 c=violet if row==1 else ink
 arrow(650,y,679,y,c,2.2)
 txt(679,y-15,184,['Hold preload','Retighten six','Hold preload'][row],22,c,True)
 arrow(868,y,906,y,c,2.2)
 trace(['AB held','AB retightened','BA held'][row],q,920,y,125,65,c)
txt(478,269,585,'Test reduced models against nine matched probe states',20,muted,False)
group('C   Material point registration')
title(15,331,440,'c','Material point registration')
txt(12,381,433,'Fixed fibres',21,ink,True,1)
arrow(143,396,176,396,muted,2.1)
txt(184,381,98,'Rainflow',21,ink,True)
arrow(286,396,316,396,muted,2.1)
txt(316,381,129,'Miner sum',21,ink,True)
cx,cy,rad=93,506,65
circle(cx,cy,rad,'E4F0F6',muted,1.8);circle(cx,cy,rad-14,white,muted,1.3)
for i in range(24):
 x0,y0=ring(cx,cy,rad-5,i*15);x1,y1=ring(cx,cy,rad,i*15);line(x0,y0,x1,y1,muted,1.15)
path('Registration arc',[ring(cx,cy,22,42.5+2.5*i)for i in range(31)],blue,1.9)
for degree,col in [(42.5,blue),(117.5,slate)]:
 xx,yy=ring(cx,cy,rad-7,degree)
 line(cx,cy,xx,yy,col,2.5,0,degree==117.5)
 if degree==42.5:circle(xx,yy,7.8,blue,white,1.7)
 else:shape('diamond',xx-9,yy-9,18,18,white,slate,2.5)
circle(cx,cy,3.7,ink)
mathtext('Angular shift',76,449,52,35,sub('φ'),23.5)
txt(12,575,164,'Bolt section',20,muted,True)
txt(177,416,270,'Normalised damage rate',20,ink,True)
left,right,top,bot=209,426,461,568
line(left,top,left,bot,muted,1.55);line(left,bot,right,bot,muted,1.55)
for y,lab in [(top,'1'),(bot,'0')]:txt(left-31,y-15,23,lab,19,muted)
for i,lab in enumerate(['−180°','0°','180°']):
 x=left+(right-left)*i/2;line(x,bot,x,bot+5,muted,1.3);mathtext('Azimuth tick '+str(i),x-33,bot+3,66,28,run(lab),18.5,muted)
for i,(col,lab)in enumerate([(blue,'Prior'),(slate,'Future')]):
 ps=[(left+(v+180)/360*(right-left),bot-(bot-top)*r)for v,r in zip(phi,rates[i])]
 path(lab+' rate at section 40',ps,col,2.8,i==1)
 for k in range(6+6*i,144,24):
    x,y=ps[k]
    if i:shape('diamond',x-4.1,y-4.1,8.2,8.2,white,col,1.8)
    else:circle(x,y,3.8,col,white,.6)
x=12
for col,label,shift in [(blue,'Prior',0),(slate,'Future',1)]:
 line(x,621,x+31,621,col,2.8,0,bool(shift))
 if not shift:circle(x+15.5,621,5.3,col)
 else:shape('diamond',x+9,614.5,13,13,white,col,2.1)
 txt(x+36,606,67,label,19.5,col,True,1);x+=89
txt(207,606,239,'Material azimuth',20,ink,True)
txt(12,642,430,'One of 144 shifts per bolt across ten sections',19.6,ink)
group('D   Competing horizons')
title(474,331,1065,'d','First fatigue limit and intervention gain')
txt(477,382,584,'First point to reach unit damage',22,ink,True)
mathtext('Ratio of joint horizons',478,421,305,89,sub('G')+run('=')+'<m:f><m:num>'+minimum('C')+'</m:num><m:den>'+minimum('A')+'</m:den></m:f>',26)
for i,(sym,key)in enumerate([('A','Retained target'),('C','Renewed target'),('B','Earliest competitor')]):
 mathtext('Horizon '+sym,800,411+i*33,52,33,sub(sym),22.5,blue)
 txt(856,413+i*33,214,key,20.5,ink,False,1)
line(480,519,1058,519,light,1.05)
txt(472,525,162,'Prior damage',21,blue,True)
txt(643,525,191,'Hold preload',21,ink,True)
txt(832,525,228,'Retighten six',21,violet,True)
for j,k in enumerate(['Retain on 04','Clear on 04']):
 y=559+j*39;txt(472,y+2,162,k,20.5,ink,True,2)
 cell(636,y,194,36,'ECF4F8');cell(833,y,226,36,'F1ECF7')
 txt(636,y+2,194,['Hold only','Renew only'][j],20.5,ink)
 txt(833,y+2,226,['Retighten only','Renew then retighten'][j],20.5,violet)
txt(477,642,585,'Include adjustment damage and check survival first',20,ink)
group('E   Bounds and decisions')
title(15,701,1065,'e','Gain bounds, measurement and advance bolt selection')
rule(358,761,966);rule(728,761,966)
txt(12,751,340,'Gain versus angular shift',22,ink,True)
txt(365,751,356,'At most one angle reading',22,ink,True)
txt(738,751,327,'Choose a bolt in advance',22,ink,True)
group('E   Attainable gains')
l,r,t,b=62,328,803,911
line(l,t,l,b,muted,1.4);line(l,b,r,b,muted,1.4)
for k in [0,50]:
 y=b-k/50*(b-t);txt(4,y-15,53,str(k)+'%',18.5,muted,False,3)
y=b-10/50*(b-t)
line(l,y,r,y,slate,1.9,0,True);txt(64,y-33,87,'10% gain',18.5,slate,True)
pts=[(l+(u+180)/360*(r-l),b-v/50*(b-t))for u,v in zip(phi,values)]
path('Normal assessment at 43500 blocks',pts,blue,3.4)
for k in range(0,144,12):circle(*pts[k],3.1,white,blue,1.65)
for i,label in enumerate(['−180°','0°','180°']):mathtext('Shift tick '+str(i),l+(r-l)*i/2-33,b+2,66,28,run(label),18.5,muted)
txt(9,944,344,'Bound the gain over all shifts',20,blue,True)
group('E   Measurement coverage')
txt(361,782,364,'Qualifying reports out of 20,736',19.5,muted)
for n,(lab,v)in enumerate(zip(['Fixed site','By prior field','Hindsight'],counts)):
 y=835+37*n
 txt(368,y-15,136,lab,19.5,ink,False,1)
 cell(500,y-8,139*v/max(counts),16,[slate,blue,'93AABD'][n])
 txt(643,y-15,72,f'{v:,}',20.5,ink,True,3)
txt(366,944,356,'Select the measurement site',20,blue,True)
group('E   Minimax choice')
txt(738,782,328,'Largest attainable life ratios',19.5,muted)
for n,(v,k,loss)in enumerate(targets[:3]):
 y=835+37*n;col=blue if n==0 else slate
 txt(743,y-15,81,'Bolt %02d'%k,19.5,col,n==0,1)
 line(833,y,833+134*v/20,y,col,3.3)
 circle(833+134*v/20,y,5,col)
 txt(968,y-15,89,f'{v:.4f}',20,ink,n==0,3)
txt(737,944,333,'Minimise worst-case regret',20,blue,True)
group('Flow   Mechanical and fatigue paths')
arrow(426,149,470,149)
arrow(229,301,229,329)
arrow(763,300,763,329)
arrow(441,471,485,471)
arrow(225,675,225,704)
arrow(766,675,766,704)
deck.save(BASE/'geometry.pptx')
save()
