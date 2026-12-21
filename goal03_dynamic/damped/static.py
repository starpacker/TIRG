"""Joint signed physical U polynomial, with a Young price adapted by shell."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'vis_flow'))
import visible as v
assert __debug__

def run(lam,z,mix=F(0)):
    def weight(k):
        p=1+F('.66871')*k
        t=lam/(z*(2*p+lam)-1)
        assert t>0 and (1/t+1/lam)/(2*p+lam)==z/lam
        return mix+(1-v.f.get(k,0))*(t-2*p)/(2*p+lam)
    cert=v.one({k:weight(k) for k in set(v.K)})
    return dict(lam=str(lam),z=str(z),certificate=cert)
if __name__=='__main__':
    args=list(map(F,sys.argv[1:])) or [F(82),F('.122')]
    print(json.dumps(run(*args),indent=2))
