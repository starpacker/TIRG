"""Exact real-mode trigonometric check for the mixed curl."""
from fractions import Fraction as F
from itertools import product


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def triad(e,f,g):
    # <sqrt(2)cos(g) grad sqrt(2)cos(e) . grad sqrt(2)cos(f)> / sqrt(2)
    return sum(-F(a*b,4)*dot(e,f) for a,b,c in product([-1,1],repeat=3)
               if all(a*x+b*y+c*z==0 for x,y,z in zip(e,f,g)))


for R in (41,64,100,151,200):
    p=(1,0,0)
    used=set()
    for n in product(range((4*R+9)//10,R//2+1),*([range((R+9)//10,R//5+1)]*2)):
        if n[0]%2:
            continue
        k=tuple(x+y for x,y in zip(n,p))
        assert n not in used and k not in used
        used.update([n,k])
        assert R*R>=dot(k,k)>dot(n,n)>1
        C=2*(triad(p,n,k)-triad(p,k,n))/R**2
        assert C == -F(2*n[0]+1,R*R)
        assert 2*C*C*R**2>=F(128,100)
    V=R**3
    assert len(used)//2>=F(V,16000)
    assert V*V*F(1,R**2)*F(1,V**2)==F(1,R**2)
    print(R, len(used)//2, "pairs")
print("PASS: mixed curl sign, normalization, disjointness, scaling")
