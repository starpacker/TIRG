"""Compare all ordered two-time integrations with the square formula, then both receipts."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import absolute
import cuts


def square(w,j):
    # Keep both d indices separately. For each live leg i the factor
    # gamma*A_i is (1-exp[-gamma*(w_i-j-1+y)]). Form products directly.
    h=F(1,250)
    denom=250000
    gamma=2*F('2.974')*h
    r=int(gamma*denom)
    assert r==gamma*denom
    live=[i for i,t in enumerate(w) if t>j]
    n=len(live)
    a,b=(0,0)
    for i in live:
        rate=2974+1000*(9,45,18,18)[i]
        a+=rate*(w[i]-j-1)
        b+=rate
    c=-h*(3*n+4)/(72*gamma**2)
    out=Counter()
    for i,k in product(live,repeat=2):
        d=c*(F(3,2)+(i==k))
        u=r*(w[i]-j-1)
        v=r*(w[k]-j-1)
        out[a,b]+=d
        out[a+u,b+r]-=d
        out[a+v,b+r]-=d
        out[a+u+v,b+2*r]+=d
    return {k:v for k,v in out.items() if v}


def main():
    assert __debug__
    count=0
    for w in cuts.words():
        for j in range(max(w)):
            assert square(w,j)==cuts.pairs(w,j),(w,j)
            count+=1
    assert count==168
    root=Path(__file__).resolve().parent
    for name,build in [('cuts',cuts.report),('absolute',absolute.main)]:
        stored=json.loads((root/(name+'.json')).read_bytes())
        assert stored==json.loads(json.dumps(build())),name
    print('OK: 168 exact square identities, cuts.json and absolute.json reproduced.')


if __name__=='__main__':
    main()
