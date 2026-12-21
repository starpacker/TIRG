"""Check combinatorial completeness, three folded cubic subgraphs and saved bounds."""
import sys
from fractions import Fraction as F
from pathlib import Path
from graphs import (lcm,graphs,matchings,prod,comb,json)
from check import compute
from eight import run,end,g,P0

here=Path(__file__).resolve().parent


def odd(n):
    return prod(range(1,n+1,2))


def counts():
    connected={}
    for n in (2,4,6,8):
        diagrams=graphs(n,allow_bridges=True)
        connected[n]=[sum(a*6**n for E,(a,u) in diagrams),
                      sum(a*2**n*len(matchings(E,n)) for E,(a,u) in diagrams)]
    for marked in (0,1):
        moments={0:1}
        for n in (2,4,6,8):
            x=sum(comb(n-1,r-1)*connected[r][marked]*moments[n-r] for r in range(2,n+1,2))
            # Inclusion-exclusion of forbidden same-vertex pairs.
            if marked:
                y=odd(n-1)*sum(comb(n,k)*(-1)**k*odd(2*n-2*k-1) for k in range(n+1))
            else:
                y=sum(comb(n,k)*(-3)**k*odd(3*n-2*k-1) for k in range(n+1))
            assert x==y
            moments[n]=x


def folded(ref):
    assert F(ref['2']['cubic_moment'])==F(6*sum(v*w for v,w in zip(g,P0)),lcm**3)
    assert F(ref['2']['projection_moment'])==F(2*sum(P0),lcm**2)
    # Gluing each three-vertex network to its reflection gives one six-vertex
    # graph. Count matching types on the glued graph, including parallel copies.
    for index,shape,m0,m1 in [(0,(1,1,2),4,4),(1,(1,2,3),1,8),(3,(2,2,2),1,3)]:
        d=ref['6']['graphs'][index]
        E,(a,u)=graphs(6)[index]
        assert tuple(map(tuple,d['edges']))==E and d['matchings']==m0+m1
        b=F(end(shape,False,False),lcm**9)
        w=F(m0*end(shape,True,False)+m1*end(shape,True,True),lcm**9)
        assert b*a*6**6==F(d['cubic'])
        assert w*a*2**6==F(d['marked'])


if __name__=='__main__':
    assert __debug__ and sys.argv[1:] in ([],['--quick'])
    counts()
    ref=json.loads((here/'checked.json').read_bytes())
    folded(ref)
    if not sys.argv[1:]:
        assert ref==json.loads(json.dumps(compute()))
    assert json.loads((here/'eight.json').read_bytes())==json.loads(json.dumps(run()))
    print('OK: pairings, folded diagrams, L8 bounds, L2/4/6 '+('saved data' if sys.argv[1:] else 'recomputation'))
