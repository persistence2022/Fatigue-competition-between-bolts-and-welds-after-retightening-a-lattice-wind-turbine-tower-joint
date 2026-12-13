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
def mark(x,y,kind='dot',s=7):
 if kind=='dot':circle(x,y,s,blue,white,1.6)
 if kind=='diamond':shape('diamond',x-s,y-s,2*s,2*s,white,'596675',3.1)
 if kind=='square':shape('rect',x-s,y-s,2*s,2*s,orange,white,1.3)
 if kind=='triangle':shape('triangle',x-s,y-s,2*s,2*s,green,white,1.3)
 if kind=='open':circle(x,y,s,white,blue,2.8)
def section(x,y,r,shift,large=False):

 circle(x,y,r,frost,muted,1.7)
 circle(x,y,.72*r,white,guide,1.4)
 if large:
  for a in range(0,360,15):
   line(*ring(x,y,.926*r,a),*ring(x,y,.995*r,a),guide,1.15)
  for a in [0,90,180,270]:
   line(*ring(x,y,.63*r,a),*ring(x,y,.77*r,a),muted,1.45)
 cardinal=45
 for a in sorted(set([cardinal,cardinal+shift])):
  line(x,y,*ring(x,y,r,a),blue if a==cardinal else '596675',1.65,0,True)
 circle(x,y,2.5,muted)
 mark(*ring(x,y,.72*r,cardinal),'dot',9.6 if large else 5.6)
 mark(*ring(x,y,r,cardinal+shift),'diamond',10.9 if large else 6.5)
def tag(x,y,name):
 text(x,y,46,33,name,25,ink,1)
def heading(x,y,w,s):
 text(x,y,w,33,s,23.5,ink,1)
def rangebar(x1,x2,y):
 line(x1,y,x2,y,body,3)
 for x in (x1,x2):line(x,y-6.5,x,y+6.5,body,2.3)
def timeline(x,y,apart):

 dx=x+210
 end=x+594
 times=[dx+(274 if apart else 78),dx+332,dx+188,dx+248]
 types=['tick','tick','square','triangle']
 colors=[blue,blue,orange,green]
 labels=['Main bolt retained','Main bolt renewed','Side bolts','Weld toes']
 cap=times[2]
 if not apart:
  shape('rect',times[0],y+41,cap-times[0],178,'E7F3FA')
  line(times[0],y+32,cap,y+32,ink,2.2,2)
  text(times[0]-45,y+4,200,25,'Extra reference blocks',18.6,ink,1,2)
  line(times[0],y+37,times[0],y+63,muted,1.35,0,True)
  line(cap,y+37,cap,y+150,muted,1.35,0,True)
 else:
  text(cap+11,y+122,163,24,'0 extra blocks',18.6,ink,1)
  line(cap,y+135,cap,y+150,muted,1.35,0,True)
 for i,(a,t,c,kind) in enumerate(zip(labels,times,colors,types)):
  yy=y+71+43*i
  text(x+15,yy-16,194,31,a,19.6,c,0)
  line(dx,yy,end-8,yy,grid,1.25)
  line(dx,yy,t,yy,c,3.15,0,i==1)
  if kind=='tick':line(t,yy-8,t,yy+8,blue,3.2)
  else:mark(t,yy,kind,8.2 if i!=3 else 10)
 line(dx,y+236,end,y+236,muted,1.7,1)
 text(dx-7,y+242,end-dx+12,26,'Time to the fatigue limit (blocks)',19.3,ink,0,2)

def section_key(y):
 mark(78,y+12,'dot',8.3)
 text(98,y,275,24,'Peak prior damage',19.7,blue,1)
 mark(78,y+39,'diamond',9.1)
 text(98,y+27,275,24,'Peak subsequent stress range',19.7,'596675',1)
def fig5():
 start(5,1000,605)
 group('Row and column guides')
 line(376,10,376,595,grid,1.3)
 line(11,302.5,989,302.5,grid,1.3)
 for j in range(2):
  y=8+303*j
  group(['A Aligned material sectors','C Separated material sectors'][j])
  tag(12,y,['(a)','(c)'][j])
  section_key(y+1)
  section(179,y+170,104,90*j,True)
  text(100,y+187,158,27,['Same fibre','Distinct fibres'][j],19.5,ink,1,2)
  if j:line(160,y+189,111,y+109,muted,1.25)
  line(198,y+189,231,y+111,muted,1.25)
  line(300,y+170,351,y+170,muted,2.1,1)
  group(['B Delay capped by side bolts','D Common side bolt limit'][j])
  tag(392,y,['(b)','(d)'][j])
  timeline(390,y+7,bool(j))
 save()
if __name__=='__main__':fig5()
