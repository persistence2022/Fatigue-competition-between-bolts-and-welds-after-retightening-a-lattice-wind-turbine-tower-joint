from pathlib import Path
import sys
from continuation import run,primary,extra
if __name__=='__main__':
    base,enc,out=map(Path,sys.argv[1:4])
    tests=[(2.5e-5,13,'_small'),(.01,8,'_large')]
    for e,d,name in tests:
        run(base,enc,out,d,sys.argv[4:]or primary,e,name)
