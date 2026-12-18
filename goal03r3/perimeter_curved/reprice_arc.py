"""Joint event with refined deterministic tails. Use a fresh process."""
from pathlib import Path
from fractions import Fraction as F
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import radius
from radius import pool
assert Path(radius.__file__).resolve()==here/'radius.py'
assert Path(pool.__file__).resolve()==here.parent/'perimeter/pool.py'
bounds=(F('9.397e-9'),F('5.057e-9'))
def collect():
    assert __debug__
    pool.receipt.risk()
    print('Recomputing signed curvature layers',flush=True)
    tail=radius.prices(True,True)
    for x,u in zip(tail,bounds):
        assert 0<x<u
        print('verified, rounded',float(x),float(u),flush=True)
    old=pool.gather(bounds,False)
    out=pool.gather(bounds)
    assert all(out[k]<=old[k] for k in old)
    assert not any(k in sys.modules for k in ('law','calendar_bound','project'))
    return out
if __name__=='__main__':print(collect())
