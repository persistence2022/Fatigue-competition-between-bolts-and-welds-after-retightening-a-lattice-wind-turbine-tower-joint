import argparse
import csv
import json
from pathlib import Path
import exposure_windows
import selection_field_check

def main():
    parser=argparse.ArgumentParser(description='Reproduce the exposure and registration analyses from the point-rate package.')
    parser.add_argument('--inputs',type=Path,default=Path(__file__).resolve().parents[2])
    parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parent)
    args=parser.parse_args()
    package=args.inputs.resolve();out=args.output.resolve();out.mkdir(exist_ok=True,parents=True)
    rows=exposure_windows.run(package,out)
    with (out/'Exposure_windows.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(['bolt_curve','weld_assessment','future','prefix_survival_end_blocks','start_open_prior_blocks','end_open_prior_blocks','width_prior_blocks','qualifying_integer_count'])
        for r in rows:
            if len(r['intervals'])>1: raise ValueError('Multiple segments require separate output rows')
            l,u=r['intervals'][0] if r['intervals'] else ('','')
            w.writerow([r['grade'],r['weld'],r['future'],r['admissible_until'],l,u,r['qualifying_width_blocks'],r['qualifying_integer_count']])
    check=selection_field_check.run(package,out)
    (out/'Candidate_verification.json').write_text(json.dumps(check,indent=2),'utf8')
    print('Verified %d exposure cases and %d target bounds.'%(len(rows),check['action_bounds']))
if __name__=='__main__':
    main()
