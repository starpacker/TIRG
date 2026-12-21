"""Apply the certificates on the same Stein coupling; no rank-based W inputs."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein'))
from apply import inputs,calculate,load
def merged():
    a=inputs()
    b=inputs('stein_diss/block')
    for k,v in b.items():
        for p,w in v.items():a[k][p]=min(a[k][p],w)
    return a
if __name__=='__main__':
    print(json.dumps(calculate(merged()),indent=2))
