from pathlib import Path
import argparse
import csv
import shutil
import subprocess
import sys
import tempfile
from embed_times import embed

base=Path(__file__).resolve().parent
source=base/'graphics'

def quantitative(out):
    tasks={2:['plot_domain'],3:['plot_restoration'],4:['draw_section_figures'],5:['draw_screening_figures'],6:['draw_retightening','draw_competing_limits'],7:['draw_observation_counts','draw_measurement_witness','draw_target_selection']}
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        work=Path(tmp)
        products=work/'Outputs'
        products.mkdir()
        with (source/'plot_inputs.csv').open(encoding='utf-8-sig',newline='') as stream:
            for row in csv.DictReader(stream):
                dest=work/('group'+row['section'])/row['plot_input']
                dest.parent.mkdir(exist_ok=True,parents=True)
                shutil.copyfile(base/row['source'],dest)
        commands=["set(groot,'defaultFigureVisible','off')"]
        for idx,functions in tasks.items():
            group='group'+str(idx)
            if idx==3:
                shutil.copyfile(source/'h1_vector_scale.m',work/group/'h1_vector_scale.m')
            for name in functions:
                shutil.copyfile(source/(name+'.m'),work/group/(name+'.m'))
                commands.append("addpath(fullfile(pwd,'"+group+"'))")
                commands.append(name if idx<4 else name+"('"+group+"','Outputs')")
        subprocess.run(['matlab','-batch',';'.join(commands)],cwd=work,check=True)
        for i in [3,4,6,7,8,9,10,11,12,13]:
            publication='Figure_'+str(i)
            old={3:'Fig03',4:'Fig11'}.get(i,publication)
            embed(products/(old+'.pdf'))
            for ext in ('.pdf','.fig'):
                shutil.copyfile(products/(old+ext),out/(publication+ext))

def schematics(out,layout_only=False):
    for i in [1,2,5]:
        name='Figure_'+str(i)
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            work=Path(tmp)
            shutil.copytree(source/name,work,dirs_exist_ok=True)
            if i==2:
                shutil.copyfile(base/'intervention/kk_pair/Rplus_field.csv',work/'Rplus_field.csv')
            task='engineering' if i==2 else 'schematics'
            params=['--data',str(base)] if i==1 else []
            subprocess.run([sys.executable,'-B','layout_'+task+'.py',*params],cwd=work,check=True)
            if layout_only:
                print('Prepared layout for',name)
                continue
            args=[] if i==2 else ['-Figure',str(i)]
            subprocess.run(['pwsh','-NoProfile','-File','draw_'+task+'.ps1',*args],cwd=work,check=True)
            for ext in ('.pdf','.pptx','.emf'):
                shutil.copyfile(work/(name+ext),out/(name+ext))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('task',choices=['plots','diagrams','layouts'])
    ap.add_argument('destination',type=Path)
    op=ap.parse_args()
    out=op.destination.resolve()
    if out.exists() and any(out.iterdir()):
        raise ValueError('Choose a fresh output directory')
    out.mkdir(parents=True,exist_ok=True)
    if op.task=='plots':
        quantitative(out)
    else:
        schematics(out,op.task=='layouts')
