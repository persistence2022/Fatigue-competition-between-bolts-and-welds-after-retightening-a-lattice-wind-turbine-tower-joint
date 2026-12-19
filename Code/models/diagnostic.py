import sys
from pathlib import Path
from prepare_models import prescribed,blocks
from response import rows

def generate(source,directory):
    model=(directory/'coupledH.inp').read_text('ascii')
    head=model[:model.index('*Step, name=HIST_01')]
    steps=(source/'intervention/kk_pair/diagnostic.inp').read_text('ascii')
    assert head.count('*End Step')==4 and steps.count('*End Step')==3
    curves=blocks(steps)
    data=rows(directory/'influence.csv')
    for name,factor in [('ML001_P05',5.),('ML002_M05',-5.),('ML003_P05',5.)]:
        c=prescribed(curves[name])
        assert len(c)==len(data)==30
        for pt in data:
            a=float(pt['permanent'])+factor*float(pt['per_q'])
            assert abs(a-c[pt['region'],int(pt['dof'])])<1.e-6
    assert '*Restart, write, overlay, frequency=1' in head.split('*Step, name=Step-4')[1]
    head='*Heading\nDiagnostic block from the permanent-load equilibrium\n*Restart, read, step=4, inc=11, end step\n'
    for act in 'HR':
        ref=(directory/('D2'+act+'.inp')).read_bytes()
        for prefix in ('coupledD2','slipD2'):
            path=directory/(prefix+act+'.inp')
            if path.exists():assert path.read_bytes()==ref
            else:path.write_bytes(ref)
    path=directory/'coupledPrior.inp'
    if path.exists():
        assert path.read_text('ascii')==head+steps
    else:path.write_bytes((head+steps).encode('ascii'))
if __name__=='__main__':generate(*[Path(x)for x in sys.argv[1:3]])
