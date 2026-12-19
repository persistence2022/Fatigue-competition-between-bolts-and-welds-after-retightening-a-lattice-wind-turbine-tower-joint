from pathlib import Path
import sys
def elastic_slip(folder):
    pair='*Contact Pair, interaction=IntProp-1, type=SURFACE TO SURFACE'
    old='*Friction, slip tolerance=0.005\n 0.3,'
    new='*Friction, slip tolerance=0.0025\n 0.3,'
    h=(folder/'coupledH.inp').read_text('ascii')
    assert h.count(old)==1 and h.count(pair)==17
    trial=h.replace(old,new)
    assert trial.replace(new,old)==h
    for tag,blob in [('slipH',trial.encode('ascii')),('slipR',(folder/'coupledR.inp').read_bytes())]:
        p=folder/(tag+'.inp')
        if p.exists():assert p.read_bytes()==blob
        else:p.write_bytes(blob)
if __name__=='__main__':elastic_slip(Path(sys.argv[1]))
