from pathlib import Path
import numpy as np
import gzip,re,sys,csv
from recover import table

def section(txt,name,act,records):
    head='*Part, name='+name+'\n'
    lead,x=txt.split(head)
    middle,end=x.split('*End Part',1)
    front,t=middle.split('*Element, type=B31\n')
    elements,sets=t.split('*Nset,',1)
    nodes={int(line.split(',')[0]):np.array([float(v) for v in line.split(',')[1:]])for line in front.splitlines()if line and not line.startswith('*')}
    elts=[tuple(map(int,line.split(',')))for line in elements.splitlines() if line and not line.startswith('*')]
    n=len(elts);nn=len(nodes)
    assert sorted(nodes)==list(range(1,nn+1)) and len(nodes)*10==n*11
    assert [e[0]for e in elts]==list(range(1,n+1))
    left={};right={};new=[]
    for e,a,b in elts:
        ia=nn+2*e-1;ib=ia+1
        for node,c in [(ia,(2*nodes[a]+nodes[b])/3),(ib,(nodes[a]+2*nodes[b])/3)]:
            front+=str(node)+', '+', '.join('%.15g'%v for v in c)+'\n'
            nodes[node]=c
        left[e]=n+2*e-1;right[e]=n+2*e
        new.extend([(left[e],a,ia),(e,ia,ib),(right[e],ib,b)])
        midpoint=(nodes[a]+nodes[b])*.5;change=np.linalg.norm((nodes[ia]+nodes[ib])*.5-midpoint)
        assert change<2.e-11
        records.append(dict(instance=name+'-1',section=e,first=left[e],centre=e,last=right[e],oldLast=b,newLast=b,shift_mm=change))
    sets='*Nset,'+sets
    sets,cn=re.subn(r'(?mi)^(\*Nset, nset=_PickedSet\d+, internal, generate\n)[^\n]+',lambda m:m[1]+'1, '+str(len(nodes))+', 1',sets)
    sets,ce=re.subn(r'(?mi)^(\*Elset, elset=_PickedSet\d+, internal, generate\n)[^\n]+',lambda m:m[1]+'1, '+str(3*n)+', 1',sets)
    assert cn==ce==1
    text=lead+head+front+'*Element, type=B31\n'+''.join('%d, %d, %d\n'%v for v in sorted(new))+sets+'*End Part'+end
    def assign(m):
        assert int(m[2])%10==1
        return m[1]+' '+str(right[int(m[2])])+','
    pattern=r'(?m)^(\*Elset, elset=_Load-'+act+r'-\d+_blel_, internal\n) *(\d+),'
    text,k=re.subn(pattern,assign,text)
    surf=r'(?m)^(\*Elset, elset=__PickedSurf\d+_END1, internal, instance='+name+r'-1\n) *(\d+),'
    text,h=re.subn(surf,lambda m:m[1]+' '+str(left[int(m[2])])+',',text)
    assert k==h==n//10,(name,k,h)
    return text
def create(base,models):
    src=gzip.decompress((base/'intervention/kk_pair/parent225.inp.gz').read_bytes()).decode('ascii').replace('\r','')
    assert src.count('*Step, name=')==4
    rec=[]
    for case,act in [('LS1','XGLS'),('LS2','BOLT')]:
        src=section(src,case,act,rec)
    assert len(rec)==960
    table(models/'beam_coordinates.csv',rec)
    src,n=re.subn(r'\*\* OUTPUT REQUESTS\n.*?\*End Step',r'*Restart, write, frequency=0\n*Output, field, frequency=0\n*Output, history, frequency=0\n*End Step',src,flags=re.DOTALL)
    assert n==4
    hold=(models/'hold.inp').read_text('ascii')
    parent=src+hold[hold.index('*Step, name=HIST_01'):]
    assert parent.count('*Step, name=')==10==parent.count('*End Step')
    (models/'meshH.inp').write_bytes(parent.encode('ascii'))
    (models/'meshR.inp').write_bytes((models/'retighten.inp').read_bytes())
if __name__=='__main__':create(Path(sys.argv[1]),Path(sys.argv[2]))
