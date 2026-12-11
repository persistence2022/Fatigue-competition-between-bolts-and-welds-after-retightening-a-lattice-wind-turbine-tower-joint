from odbAccess import openOdb
import csv
o=openOdb(path="slider4.odb",readOnly=True)
with open("benchmark_abaqus.csv","w",newline="") as stream:
    wr=csv.writer(stream)
    wr.writerow(["step","element","solver_MPa","peeq"])
    for name,step in o.steps.items():
        frame=step.frames[-1]
        v={r.elementLabel:r.data for r in frame.fieldOutputs['PEEQ'].values}
        for r in frame.fieldOutputs['S'].values:
            wr.writerow([name,r.elementLabel,float(r.data[0]),float(v[r.elementLabel])])
o.close()
