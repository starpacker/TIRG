"""Exact finite-camera mixed difference, shifted to the earliest exposure."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import cache
from math import factorial,prod
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_sigma.propagation import weights,legs,h,zero,dot,modes,m,beta,g,end,neg
assert __debug__
def groups():
    rows=weights()
    assert len(rows)==60
    pure=Counter()
    sets=defaultdict(Counter)
    for tau,w in rows.items():
        t=sorted(set(tau))
        assert t[0]==0 and len(t) in (2,3)
        for x,y in zip(t,t[1:]):
            label=tuple(int(z>x) for z in tau)
            pure[label,y-x]+=w
        if len(t)==3:
            pattern=tuple(t.index(z) for z in tau)
            sets[pattern][t[1],t[2]-t[1]]+=w
    assert not any(pure.values()) and sum(rows.values())==0
    assert len(sets)==6
    W={(1,1):F(6),(1,2):F(-2),(2,1):F(-2),(1,3):F(1,3),(3,1):F(1,3),(2,2):F(1,4)}
    C={p:r[1,1]/6 for p,r in sets.items()}
    assert all(r=={k:v*C[p] for k,v in W.items()} for p,r in sets.items())
    assert C=={(2,1,0,1):F(1,2),(0,1,1,2):F(-1,2),
               (0,1,0,2):F(-1,6),(2,1,0,2):F(1,6),
               (2,1,0,0):F(1,6),(0,1,2,2):F(-1,6)}
    def mixed(i,j):
        return sum(z*u**i*v**j for (u,v),z in W.items())/(factorial(i)*factorial(j))
    mult=[[mixed(r,n-r) for r in range(1,n)] for n in range(2,6)]
    assert mult==[[1],[0,0],[0,0,0],[F(1,4),F(1,6),F(1,6),F(1,4)]]
    return C,W,dict(words=len(rows),pure_classes=len(pure),pure_nonzero=0,
               patterns={''.join(map(str,k)):str(v) for k,v in C.items()},
               mixed={n:list(map(str,a)) for n,a in enumerate(mult,2)})
if __name__=='__main__':print(json.dumps(groups()[2],indent=1))
