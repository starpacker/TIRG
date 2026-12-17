"""Independent deterministic checks of the drift proof, no input data generated."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import prod
from scipy.special import kv
import numpy as np

def secant():
    # Literal equality as a polynomial. Keys are subsets using the late value.
    for c in [(F(-1),F(2),F(-3)),(F(115,1000),F(4,11),F(9,10))]:
        lhs={s:F() for s in product([0,1],repeat=3)}
        rhs=lhs.copy()
        for i in range(3):
            j,k=(i+1)%3,(i+2)%3
            for t in [0,1]:
                for u in [0,1]:
                    s=tuple(t if v==i else u for v in range(3))
                    if t!=u:lhs[s]+=c[i]*(2*t-1)
                    rhs[s]+=(c[i]-c[j]-c[k])*(2*t-1)/2
        for s in rhs:rhs[s]+=sum(c)/2*prod(2*t-1 for t in s)
        assert lhs==rhs
    print('secant, exact coefficient checks',len(lhs)*2)

def input_caps():
    from drift import D2,D4,G2,G4
    source=Path(__file__).resolve().parents[2]/'bridge'/'both.txt'
    table={int(s.split()[1]):s.split()[2:] for s in source.read_text('utf8').splitlines() if s.startswith('norms ')}
    for k,row in ((3,D2),(9,D4),(15,G2),(21,G4)):
        assert len(row)==len(table[k])==3
        assert all(F(u)>F(v) for u,v in zip(row,table[k]))
    print('bridge outward caps',12)

def majorant():
    checks=0
    for k,b in product((F(1),F(7,5),F(2),F(31,3)),[F(t,4) for t in range(35)]):
        opts=[]
        if b>=2*k:opts.append((F(1),F()))
        else:
            d=k-b/2
            for alpha in (F(11,10),F(23,4),F(101,3)):
                opts.append((alpha,max(F(),alpha*d*d/(alpha-1)-b*b/4)))
            if k<b:opts.append((b*b/(4*k*(b-k)),F()))
        for a,r in opts:
            for w in [F(),k,b,k+b,F(117,2)]:
                assert w*max(w-b,F())<=r+a*max(w-k,F())**2
                checks+=1
    print('majorant rational probes',checks)

def radial():
    t=np.linspace(.001,80,20000)
    exact=t*kv(1,t)
    upper=np.exp(-t)*np.sqrt(np.pi*t/2)*(1+3/(8*t))
    assert np.all(exact<upper)
    print('exponential product numerical ratio',max(exact/upper))

if __name__=='__main__':
    secant()
    majorant()
    radial()
    input_caps()

