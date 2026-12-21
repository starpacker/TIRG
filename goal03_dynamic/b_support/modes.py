"""Propagate the updated Stein coupling into the eighth moments of the visible modes."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'paired_caps'))
from second import b,update
assert __debug__
if __name__=='__main__':
    update()
    B=list(map(F,['.530361','.403147','.264882']))
    t=[b.mode(i,8) for i in range(3)]
    assert all(x<=y for x,y in zip(t,B))
    print(json.dumps(dict(norm8=list(map(b.out,t)),upper8=list(map(str,B)),
        powers={p:[b.out(b.mode(i,p)**p) for i in range(3)] for p in (2,4,6,8,12)}),indent=1))
