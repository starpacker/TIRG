"""Keep all five lower corrections in one stationary solve."""
from pathlib import Path
import sys
d=Path(__file__).resolve().parent
sys.path.insert(0,str(d.parent/'density_budget'))
from low import *
if __name__=='__main__':
    data=list(sources())
    for key in ['density_third','density_cycle']:
        data.append(p.pl.source(d.parent/key/'returned.json.gz'))
    assert p.s.read('density_third/returned')['scale']==p.grid==p.s.read('density_cycle/down')['low']['scale']
    print(json.dumps(adjust(d,data,'--store'in sys.argv),indent=1))
