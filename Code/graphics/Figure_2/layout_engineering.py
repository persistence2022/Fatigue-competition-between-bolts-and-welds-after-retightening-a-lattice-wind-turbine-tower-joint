from pathlib import Path
from copy import deepcopy
from collections import Counter
import json, csv, hashlib
import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Pt
from pptx.enum.shapes import MSO_SHAPE,MSO_CONNECTOR
from pptx.enum.text import PP_ALIGN,MSO_ANCHOR
from pptx.dml.color import RGBColor
from pptx.oxml.xmlchemy import OxmlElement
from pptx.oxml.ns import qn
from lxml import etree
here=Path(__file__).resolve().parent
ref_file=here/'Engineering_vectors.pptx'
assert hashlib.sha256(ref_file.read_bytes()).hexdigest()=='0598fdf519f5d4ec285e838931d1790be2074bfea88151d2bc07d3bfa2b9cfa8'
pres=Presentation(ref_file);assert len(pres.slides)==1
slide=pres.slides[0];pres.slide_width=Pt(1000);pres.slide_height=Pt(680)
S=slide.shapes
assert len(S)==2
ink='172F40';muted='48606E';grid='C6D6DD';blue='0072B2';orange='D55E00';white='FFFFFF'
def rgb(s):return RGBColor.from_string(s)
def tag(shape,panel,label):shape.name=panel+' '+label;return shape
def place_group(shape,name,x,y,h):
 scale=h/shape.height.pt;shape.width=Pt(shape.width.pt*scale);shape.height=Pt(h);shape.left=Pt(x);shape.top=Pt(y);shape.name=name
tower,joint=S[0],S[1];place_group(tower,'A original tower vectors',107,17,282);place_group(joint,'B original KK vectors',554,16,280)
def item(kind,panel,desc,x,y,w,h,fill=None,stroke=None,width=1):
 t=tag(S.add_shape(kind,Pt(x),Pt(y),Pt(w),Pt(h)),panel,desc)
 if fill:t.fill.solid();t.fill.fore_color.rgb=rgb(fill)
 else:t.fill.background()
 if stroke:t.line.color.rgb=rgb(stroke);t.line.width=Pt(width)
 else:t.line.fill.background()
 return t
def txt(panel,key,x,y,w,h,s,sz=20,color=ink,bold=False,align=1,italic=False):
 t=tag(S.add_textbox(Pt(x),Pt(y),Pt(w),Pt(h)),panel,key)
 fr=t.text_frame;fr.word_wrap=False;fr.margin_left=fr.margin_right=fr.margin_top=fr.margin_bottom=0;fr.vertical_anchor=MSO_ANCHOR.MIDDLE
 p=fr.paragraphs[0];p.alignment={1:PP_ALIGN.LEFT,2:PP_ALIGN.CENTER,3:PP_ALIGN.RIGHT}[align]
 p.space_after=Pt(0);p.space_before=Pt(0)
 run=p.add_run();run.text=s;run.font.name='Times New Roman';run.font.size=Pt(sz);run.font.bold=bold;run.font.italic=italic;run.font.color.rgb=rgb(color)
 return t
def vec(panel,key,x,y,u,v,color=muted,lw=1.4,head=False,dash=False):
 t=tag(S.add_connector(MSO_CONNECTOR.STRAIGHT,Pt(x),Pt(y),Pt(u),Pt(v)),panel,key)
 t.line.color.rgb=rgb(color);t.line.width=Pt(lw)
 ln=t._element.spPr.find(qn('a:ln'))
 if dash:el=OxmlElement('a:prstDash');el.set('val','dash');ln.append(el)
 if head:el=OxmlElement('a:tailEnd');el.set('type','triangle');ln.append(el)
 return t
def point(panel,key,x,y,r,col=blue):
 return item(MSO_SHAPE.OVAL,panel,key,x-r,y-r,2*r,2*r,col,white,.8)
def poly(panel,key,paths,fill=None,stroke=None,lw=.4,closed=False):

 arr=np.vstack(paths);left,top=arr.min(0);right,bottom=arr.max(0)
 width=max(.0002,right-left);height=max(.0002,bottom-top);sc=10000
 t=item(MSO_SHAPE.RECTANGLE,panel,key,left,top,width,height,fill,stroke,lw)
 sp=t._element.spPr;old=sp.find(qn('a:prstGeom'))
 geom=OxmlElement('a:custGeom');sp.replace(old,geom)
 for k in ['avLst','gdLst','ahLst','cxnLst']:geom.append(OxmlElement('a:'+k))
 rect=OxmlElement('a:rect')
 for k,v in {'l':'l','t':'t','r':'r','b':'b'}.items():rect.set(k,v)
 geom.append(rect);lst=OxmlElement('a:pathLst');geom.append(lst)
 path=OxmlElement('a:path');path.set('w',str(max(1,round(width*sc))));path.set('h',str(max(1,round(height*sc))));lst.append(path)
 if fill is None:path.set('fill','none')
 for pp in paths:
  for k,(x,y) in enumerate(pp):
   e=OxmlElement('a:moveTo' if k==0 else 'a:lnTo');pt=OxmlElement('a:pt');pt.set('x',str(round((x-left)*sc)));pt.set('y',str(round((y-top)*sc)));e.append(pt);path.append(e)
  if closed:path.append(OxmlElement('a:close'))
 return t
def marker(panel,x,y,name):txt(panel,'panel '+name,x,y,45,28,name,25,ink,True)
marker('A',12,9,'(a)');marker('B',507,9,'(b)');marker('C',12,329,'(c)');marker('D',507,329,'(d)')
vec('Layout','vertical rule',495,10,495,667,grid,1.3)
vec('Layout','horizontal rule',12,317,988,317,grid,1.3)

txt('A','tubular segment',232,171,218,25,'Tubular segment',20)
vec('A','tubular leader',225,184,147,183)
txt('A','lattice segment',232,222,220,26,'Lattice segment',20)
vec('A','lattice leader',226,235,151,231)
vec('A','section elevation',134.2,286.0,159.8,286.0,blue,3.2)
vec('A','elevation leader',160.5,286,219,286,blue,1.85)
txt('A','location',231,268,238,33,'Segment 2, 11.7 m',21,blue,True)
txt('B','tower column',788,22,198,28,'Tower column',19.6)
vec('B','column leader 1',781,36,704,36)
vec('B','column leader 2',704,36,670,25)
txt('B','gusset plate',788,91,201,28,'Bolted gusset plate',19.6)
vec('B','plate leader',781,105,677,112)
txt('B','flange interface',788,141,206,29,'Flange interface',20,blue,True)
vec('B','flange leader',781,156,683,156,blue,1.9)
txt('B','brace',788,226,198,28,'Diagonal brace',19.6)
vec('B','brace leader',781,240,705,244)
nodes=pd.read_csv(here/'FLX_nodes.csv',float_precision='round_trip').set_index('node');faces=pd.read_csv(here/'FLX_faces.csv',float_precision='round_trip');bolts=pd.read_csv(here/'main_bolt_centres.csv',float_precision='round_trip').set_index('bolt_id')
keys=faces[['n1','n2','n3','n4']].to_numpy(dtype=int);nd=nodes[['x','y']]
xy=nd.loc[keys.ravel()].to_numpy().reshape(-1,4,2)
center4=bolts.loc['main_04',['cx','cy']].to_numpy(dtype=float)
origin=np.array([236.,503.]);scale=.201;sg=np.array([1.,-1.])
def ring_map(a):return origin+a*scale*sg
edges=Counter(tuple(sorted([int(i),int(k)])) for v in keys for i,k in zip(v,np.roll(v,-1)))
assert set(edges.values())=={1,2}
for multiplicity,colour,thick in [(2,'607F8E',.36),(1,ink,.85)]:
 kk=np.array([k for k,c in edges.items() if c==multiplicity])
 for i in range(0,len(kk),250):
  seg=kk[i:i+250];coords=ring_map(nd.loc[seg.ravel()].to_numpy().reshape(-1,2,2))
  poly('C',f'FLX edges {multiplicity} set {i//250+1}',coords,stroke=colour,lw=thick)
for k,b in bolts.iterrows():
 if b.weak_sector:point('C','retightened '+k,*ring_map(b[['cx','cy']].to_numpy(dtype=float)),3.9)
rad=95.
left,bottom=center4-rad;right,top=center4+rad
p=ring_map(np.array([left,top]));w=2*rad*scale
item(MSO_SHAPE.RECTANGLE,'C','detail window',*p,w,w,None,blue,2.6)
vec('C','detail leader',p[0],p[1]+w,p[0]-26,p[1]+w+20,blue,1.65)
txt('C','window label',p[0]-145,p[1]+w+7,111,26,'Bolt 04',19.8,blue,True,3)
point('C','bolt key',166,488,5.5)
txt('C','bolt legend',179,473,149,29,'Retightened (6)',18.8,blue,True)
item(MSO_SHAPE.OVAL,'C','other bolt key',160.8,512.8,10.4,10.4,white,muted,1.2)
txt('C','other bolt legend',179,503,149,29,'Other bolts (18)',18.8,muted,True)
vec('C','scale',384,623,384+250*scale,623,ink,2.1)
for q in [384,384+250*scale]:vec('C','scale cap',q,619,q,627,ink,1.4)
txt('C','scale label',350,630,118,25,'250 mm',18.6,ink,False,2)
vec('C','x axis',36,579,76,579,muted,1.6,True)
vec('C','y axis',36,579,36,539,muted,1.6,True)
txt('C','axis x',78,564,22,25,'x',17.6,muted,False,1,True)
txt('C','axis y',27,512,22,25,'y',17.6,muted,False,1,True)
def clip_axis(poly,axis,limit,sgn):
 if not len(poly):return []
 out=[];prev=poly[-1];inside=(prev[axis]-limit)*sgn>=0
 for cur in poly:
  keep=(cur[axis]-limit)*sgn>=0
  if inside != keep:
   frac=(limit-prev[axis])/(cur[axis]-prev[axis]);out.append(prev+frac*(cur-prev))
  if keep:out.append(cur)
  prev=cur;inside=keep
 return out
x0,y0=548.,368.;dim=256.;zoom=dim/(2*rad)
def cmap(a):return np.array([x0,y0])+np.array([a[0]-left,top-a[1]])*zoom
pal=['EFF3FF','C6DBEF','9ECAE1','6BAED6','3182BD','08519C']
mask=(xy[:,:,0].max(1)>left)&(xy[:,:,0].min(1)<right)&(xy[:,:,1].max(1)>bottom)&(xy[:,:,1].min(1)<top)
rows=[]
for row,v in zip(faces[mask].itertuples(index=False),xy[mask]):
 vv=list(v)
 for axis,cut,direction in [(0,left,1),(0,right,-1),(1,bottom,1),(1,top,-1)]:vv=clip_axis(vv,axis,cut,direction)
 if len(vv)<3:continue
 val=row.face_mean_change_MPa;idx=int(val//3)
 assert 0<=idx<len(pal)
 poly('D',f'FLX element {row.element} {row.side}',[np.array([cmap(p) for p in vv])],pal[idx],'546B7C',.47,True)
 rows.append([row.element,row.side,row.n1,row.n2,row.n3,row.n4,val,3*idx,3*(idx+1)])
assert len(rows)>50
pd.DataFrame(rows,columns=['element','side','n1','n2','n3','n4','face_mean_change_MPa','lower_class_MPa','upper_class_MPa']).to_csv(here/'visible_pressure_faces.csv',index=False)
item(MSO_SHAPE.RECTANGLE,'D','window extent',x0,y0,dim,dim,None,blue,1.65)
p=cmap(center4);txt('D','bolt index',p[0]-19,p[1]-13,38,25,'04',20,blue,True,2)
txt('D','colour key',822,364,174,29,'Pressure change',20.3,ink,True)
txt('D','unit',822,392,173,27,'R+ minus H (MPa)',18.7,ink)
by=438.;step=24.
for k,col in enumerate(pal):
 item(MSO_SHAPE.RECTANGLE,'D','class '+str(k),839,by+(5-k)*step,31,step,col,col,.35)
for k in range(7):
 yy=by+(6-k)*step
 vec('D','legend tick',870,yy,876,yy,ink,1.15)
 txt('D','colour value '+str(k),885,yy-12,52,25,str(k*3),18.6,ink)
item(MSO_SHAPE.RECTANGLE,'D','outside contact surface',831,615,18,18,white,muted,1.1)
txt('D','outside contact key',856,598,141,26,'Outside contact',18.5,ink)
txt('D','outside surface key',856,622,134,26,'surface',18.5,ink)
bx=658.;by=649.
vec('D','scale',bx,by,bx+50*zoom,by,ink,2)
for q in [bx,bx+50*zoom]:vec('D','scale cap',q,by-4,q,by+4,ink,1.4)
txt('D','scale label',bx+50*zoom+8,by-12,100,24,'50 mm',18.6)
pres.core_properties.title='Tower location, joint geometry and flange contact pressure'
pres.core_properties.subject='Segment 2 and the FLX contact surface'
pres.save(here/'engineering_drawing.pptx')
(here/'plot_mapping.json').write_text(json.dumps({'source_groups':{'tower':476,'KK':477},'assembly_axes':{'right':'+x','up':'+y'},'ring_map_pt_per_mm':scale,'crop_origin_xy_mm':[left,bottom],'crop_extent_mm':[2*rad,2*rad],'crop_center_main':'main_04','crop_scale_pt_per_mm':zoom,'face_count_visible':len(rows),'visible_face_mean_range_MPa':[min(r[6] for r in rows),max(r[6] for r in rows)],'interval_edges_MPa':[3*k for k in range(7)],'display_value':'Difference of retightened AB and held AB at the same load node pressures averaged over the four original corner nodes. Clipping changes only the drawn polygon.'},indent=2),'utf8')
print(len(rows),'visible faces and',len(edges),'unique edges')
