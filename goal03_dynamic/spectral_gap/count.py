"""Independent count by ordered lattice walks and exact multiplicities."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product,permutations
from math import factorial,prod
from collections import Counter
import json
assert __debug__
here=Path(__file__).resolve().parent
def count(R):
    S=[(a,b,c,4500*(a*a+b*b+c*c)+1487) for a,b,c in product(range(-3,4),repeat=3)
       if a*a+b*b+c*c<=9]
    assert len(S)==123
    q=Counter({(0,0,0,0):1})
    hist=Counter()
    # Ordered words, allowing zero letters anywhere.
    while q:
        u=Counter()
        for (x,y,z,t),w in q.items():
            for a,b,c,e in S:
                if t+e<500*R:
                    u[x+a,y+b,z+c,t+e]+=w
        for (x,y,z,t),w in u.items():
            if not (x or y or z):hist[t]+=w
        q=u
    return hist
def independent(name):
    src=json.loads((here/(name+'.json')).read_bytes())
    target=count(src['R'])
    from modes import states,dec
    aggregate=Counter()
    hist=Counter()
    for v in states(src['R']):
        u=dec(v)
        assert tuple(map(sum,zip(*u)))==(0,0,0)
        h=sum(1487+4500*sum(x*x for x in k) for k in u)
        words=len({tuple(sorted(tuple(s[i]*k[p[i]] for i in range(3)) for k in u))
                   for p in permutations(range(3)) for s in product((-1,1),repeat=3)})
        hist[h]+=1
        aggregate[h]+=words*(factorial(len(v))//prod(factorial(v) for v in Counter(u).values()))
    assert aggregate==target
    assert {str(k):v for k,v in hist.items()}==src['real_modes_by_rate']
    return dict(low_ordered_words=sum(target.values()),rates=len(target),orbits=sum(hist.values()))
if __name__=='__main__':print(json.dumps({k:independent(k) for k in ('checked','higher')},indent=1))
