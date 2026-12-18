"""Exact 123-mode covariance contractions through four centered quartic vertices."""
from collections import defaultdict,Counter
from itertools import combinations,permutations,product
from fractions import Fraction as F
from math import factorial,lcm,prod
from functools import lru_cache
from mpmath import iv
iv.dps=52
R=iv.mpf
def rr(x):return R(x.numerator)/x.denominator
def kinetic():
    q={i+64*j+4096*k:9*(i*i+j*j+k*k) for i,j,k in product(range(-3,4),repeat=3) if i*i+j*j+k*k<=9}
    assert len(q)==123 and max(q.values())==81
    return q
def convolution(a,b):
    c=defaultdict(int)
    for i,x in a.items():
        for j,y in b.items():c[i+j]+=x*y
    return dict(c)
def moments(c,verbose=False):
    Q=kinetic()
    q={k:1/(c+v) for k,v in Q.items()}
    m=sum(q.values())
    b=(c-1)/2-m/4
    f={0:F(1),2:b,4:F(-1,24)}
    denom=lcm(*(v.denominator for v in q.values()))
    A=[{0:1},{k:int(x*denom) for k,x in q.items()}]
    for j in range(2,5):A.append(convolution(A[-1],A[1]))
    edges=tuple(combinations(range(4),2))
    def ordered(w,P):
        return tuple(w[edges.index(tuple(sorted((P[i],P[j]))))] for i,j in edges)
    def score(w):
        return (prod(len(A[w[k]]) for k in (0,1,3)),w)
    def orientation(w):return min((ordered(w,P) for P in permutations(range(4))),key=score)
    @lru_cache(None)
    def integral(w):
        a,b,c0,d,e,f=[A[i] for i in w]
        # Signed integers encode momenta without carries for these ranges.
        value=0
        for i,x in a.items():
            for j,y in b.items():
                z=c0.get(i+j,0)
                if not z:continue
                value+=x*y*z*sum(u*e.get(i-k,0)*f.get(j+k,0) for k,u in d.items())
        return F(value,denom**sum(w))
    sums=[F(0)]*5
    classes=Counter()
    for w in product(range(5),repeat=6):
        d=tuple(sum(v for edge,v in zip(edges,w) if i in edge) for i in range(4))
        n=sum(x>0 for x in d)
        if d[:n].count(0) or set(d)-{0,2,4}:continue
        coeff=F(prod(factorial(x) for x in d),prod(factorial(x) for x in w))
        k=orientation(w)
        sums[n]+=coeff*prod(f[x] for x in d)*integral(k)
        classes[n]+=1
    assert sums[0]==1 and sums[1]==0 and sums[2]>0 and sums[4]>sums[2]**2
    if verbose:
        print('labeled diagrams',classes,'integrals',integral.cache_info().currsize)
    return m,sums
def price(c,verbose=False):
    m,vals=moments(c,verbose)
    det=iv.sqrt(prod((v+2)/(v+rr(c)) for v in kinetic().values()))
    d=(c-1)*m/2-m*m/8
    cap=F(3,2)*(c-1)**2-d
    a,b,h=vals[2:]
    # Orthogonal polynomial of degree 2 for the measure tilted by cap-Y.
    d0,d1,d2,d3=cap,-a,cap*a-b,cap*b-h
    u=(d2*d1-d3*d0)/(d0*d2-d1**2)
    v=-(d2+u*d1)/d0
    Q=iv.sqrt(rr(u*u-4*v))
    x,y,z=(-rr(u)-Q)/2,(-rr(u)+Q)/2,rr(cap)
    assert x<y<z
    def w(i,j,k):return (rr(a)+j*k)/((i-j)*(i-k))
    nodes=(x,y,z)
    weights=(w(x,y,z),w(y,x,z),w(z,x,y))
    for i in range(5):
        gap=sum(p*t**i for p,t in zip(weights,nodes))-rr(vals[i])
        assert gap.a<=0<=gap.b
    assert all(p>0 for p in weights)
    high=sum(p*iv.exp(t) for p,t in zip(weights,nodes))
    # Two-node cubic lower.
    x,y=(rr(b/a)-iv.sqrt(rr((b/a)**2+4*a)))/2,(rr(b/a)+iv.sqrt(rr((b/a)**2+4*a)))/2
    low=(y*iv.exp(x)-x*iv.exp(y))/(y-x)
    scale=det*iv.exp(rr(d))
    if verbose:
        print('c',c,'moments',*[float(v) for v in vals],'Ymax',float(cap))
        print('nodes, weights',*[float(z.mid) for z in nodes+weights])
    return low*scale,high*scale
if __name__=='__main__':
    import sys
    for c in sys.argv[1:] or ['2.8']:
        lo,high=price(F(c),True)
        print('partition',lo.a,high.b,flush=True)
