"""Charged Hessian and weighted Wick bound for centered cubic Fourier force."""
from passive import P,J,R,sqrt,iv,h,c,q
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
K={v:1+9*sum(x*x for x in v) for v in product(range(-3,4),repeat=3) if sum(x*x for x in v)<=9}
I=((1,0,0),(1,1,0),(2,1,0))
cov={v:F(1,s) for v,s in K.items()}
H=sum(cov.values())
Z=R('.19085')
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def rr(f):return R(f.numerator)/f.denominator
@lru_cache(None)
def constants(i):
    k=I[i]
    B={}
    for x,u in cov.items():
        for y,v in cov.items():
            z=add(x,y);B[z]=B.get(z,F(0))+u*v
    def w(p):return F(abs(dot(k,p)),dot(k,k))*cov.get(p,0)
    W={y:(w(sub(k,y))+w(add(k,y)))/2 for y in B}
    D=2*sum(W[z]*v for z,v in B.items())
    diag=8*sum(W[z]**2*v**2 for z,v in B.items())
    wick=48*sum(u**2*sum(v*W[sub(y,x)] for y,v in cov.items())**2 for x,u in cov.items())
    rho=max(v for z,v in W.items() if z!=(0,0,0))
    v0=F(1,q[i])
    assert rho<v0 and 2*H*v0>(v0-rho)*24
    return rr(D),rr(D*D+diag+wick),rr(rho),rr(v0)
@lru_cache(None)
def cubic(i,p):
    assert p in (4,6,8,10,12,16)
    D,D2,rho,v0=constants(i)
    m=p//2
    values=[(D2/Z)**R('.5')]
    if m>2:
        def peak(r,left):
            edge=24*(m-2)-v0*rr(H)**2/r
            t=R(left) if edge<R(left) else edge if edge.a>=R(left) else R([left,edge.b])
            return (r*t+v0*rr(H)**2)**(m-2)*iv.exp(-t/24)
        fee=max(peak(rho,0).b,peak(v0,576).b)
        values=[(D2*fee/Z)**(1/R(m))]
    return sqrt(values[0]*m/4).b
alpha=[1-h*(R(y)+rr(H)/2) for y in q]
if __name__=='__main__':
    print('bare width',float(H))
    for i in J:
        print('i, D1, D2, rho, v0, L4 through L16',i,*[float(x.b) for x in (*constants(i),*[cubic(i,j) for j in (4,6,8,10,12,16)])])
