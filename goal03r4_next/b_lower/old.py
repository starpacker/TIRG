"""Original corrected 03R.3 chain, all columns on the same population event."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from functools import lru_cache
root=Path(__file__).resolve().parents[2]/'goal03r3'
sys.path[:0]=[str(root/'timeblock'),str(root.parent)]
import window
import bridge as prior
from bridge import baseline,conditioned,same,old
from window import R,rr,iv,hull
sq=iv.sqrt
raw=json.loads((root/'joint.txt').read_text(encoding='utf8').strip().splitlines()[-1])
forms=window.primary(raw['forms'])
assert forms.pole(F(0))==tuple(F(raw['prep'][x]) for x in ('even','odd'))
def radii(d):
    return prior.radius(d,forms.charge(same.capped(d,0,0)))
def display(*args):
    print(*[float(x.b) if hasattr(x,'_mpi_') else x for x in args],flush=True)
if __name__=='__main__':
    iv.dps=44
    rd=radii('1')
    cols=prior.calc()
    for i in [48,52,56,60,63]:
        display(i,rd(i),*cols[i])
        display('pieces',*(v for t,p,v in conditioned.pieces(i)))
    print('cal',prior.cal.mu)
