"""Real Fourier convolution multipliers for the static regression shift.
No integration. All the accepting inequalities are integer inequalities.
"""
from collections import Counter
from itertools import product
from functools import lru_cache
from math import lcm
from fractions import Fraction as F

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(x):return tuple(-a for a in x)
def convolution(v,w):
    s=Counter()
    for x,c in v.items():
        for y,d in w.items():s[add(x,y)]+=c*d
    return s
def weighted(v,w,den,n=45):
    # Pairs with the same b give the same positive integer denominator.
    # M = diag(C 1) + C with C_(a,b) = v_i w_j / 2 at a=i+j,b=i-j.
    A,B,D=[],[],[]
    labels={}
    def index(x):
        k=tuple(sorted(map(abs,x)))
        return labels.setdefault(k,len(labels))
    edges=Counter()
    for x,c in v.items():
        for y,d in w.items():
            k,l=add(x,y),add(x,neg(y))
            if k==tuple(sorted(map(abs,k))):
                edges[index(k),index(l)]+=c*d
    edges=[(i,j,w) for (i,j),w in edges.items()]
    h=[1]*len(labels)
    for _ in range(n):
        u=[0]*len(h)
        for i,j,c in edges:u[i]+=c*(h[i]+h[j])
        assert min(u)>0
        m=max(u)
        h=[1+(x*10**16)//m for x in u]
    u=[0]*len(h)
    for i,j,c in edges:u[i]+=c*(h[i]+h[j])
    return max(F(x,2*den*y) for x,y in zip(u,h))

@lru_cache(None)
def constants():
    q={k:2+9*sum(z*z for z in k) for k in product(range(-3,4),repeat=3) if sum(z*z for z in k)<=9}
    assert len(q)==123
    den=lcm(*q.values())
    v={x:den//n for x,n in q.items()}
    g={x:1 for x in v}
    assert F(sum(v.values()),den)>F('1.882')**2
    assert F(sum(a*a for a in v.values()),den**2)>F('.6068')**2
    ab=convolution(v,v)
    res=[weighted(v,g,den),weighted(v,v,den**2),weighted(ab,v,den**3),weighted(ab,ab,den**4)]
    print('real product constants 1, 2, 3, 4',*[float(x)**.5 for x in res],flush=True)
    return res
if __name__=='__main__':constants()


@lru_cache(None)
def radius():
    k,v,c,d=constants()
    assert k<F('1.447')**2 and v<F('.557')**2 and c<F('.582')**2 and d<F('.758')**2
    assert d<F('.871')**4
    for i in sorted(set(sum(z*z for z in x) for x in product(range(-3,4),repeat=3))):
        if i>9:continue
        K=9*i
        # dyadic check of (1-sqrt(1-.002*(K+2)))/.001 - K - 1
        l=F(0);r=F('4.8')
        def high(x):return (1-F('.001')*(x+K+1))**2<1-F('.002')*(K+2)
        assert high(r) and not high(l)
        for _ in range(40):
            y=(l+r)/2
            if high(y):r=y
            else:l=y
        assert r*r<F('.709')**2*(K+2)
        if i==0:assert l*l>F('.708')**2*(K+2)
    u,p=map(F,('1.882','.6068'))
    s=F('1.24')
    # y=||X||4>=2. Increase r to 1.24 t and use the improved derivatives.
    assert u>F('1.447')*s
    assert (u-F('1.447')*s)*2>F('.709')*s-F('.708')
    assert u**2*p>(F('.871')*s**2)**2 and u*p>F('.582')*s**3
    assert F('.434')**4*6**4>45
    return s

def small(t):
    # y<2 implies m(X) <= sqrt(.0005)*(4.8 y + .434 y^3).
    y=F(2)
    r=F(float(t))*radius()
    z=F('4.8')*y+F('.434')*y**3
    z+=r*(F('.709')+F('1.447')*y*y/2)+r**2*F('.871')*y/2+r**3*F('.582')/6
    assert F('.022361')**2>F('.0005')
    return z*F('.022361')

