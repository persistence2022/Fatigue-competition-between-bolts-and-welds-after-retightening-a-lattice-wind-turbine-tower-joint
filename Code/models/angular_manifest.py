from pathlib import Path
import numpy as np
from recover import extract,digest,table
import csv,sys,json
def manifest(root,rates,stride=1):
 cfg=json.loads((root/'competition/config.json').read_bytes())
 assert stride in [1,2,5,10,25,50]
 rows=[]
 for name in cfg['old']:
  label='500_'+name
  with (rates/(label+'_grid.csv')).open(encoding='utf-8-sig')as f:
   tags=list(csv.DictReader(f))
  for row in tags:
   channel=row['channel'];p=rates/(label+'_'+channel+'.bin')
   n=1 if channel.endswith('normal') else 2401 if channel.endswith('sector') else 7200
   assert p.stat().st_size%(n*8)==0
   rows.append(dict(field=name,channel=channel,file=p.name,angles=n,sections=p.stat().st_size//(n*8),stride=stride,sha256=digest(p)))
 table(rates/'angular.csv',rows)
