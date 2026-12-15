"""Fourth moment bounds for parity-split Hilbert-valued Gaussian polynomials."""
from math import comb, factorial, isqrt, prod
from itertools import product
from functools import lru_cache
from fractions import Fraction as F
from heapq import heappush, heappop

groups=((0,2,4),(6,),(1,3,5),(7,))
scale = 2**19


@lru_cache(None)
def hermites(i,j,k,l):
    # Square of E[h_i h_j h_k h_l], for normalized probabilists' Hermites.
    total=0
    for u in range(min(i,j)+1):
        t=i+j-2*u
        r=k+l-t
        if r<0 or r%2 or r//2>min(k,l):
            continue
        v=r//2
        total+=factorial(t)*comb(i,u)*comb(j,u)*factorial(u)*comb(k,v)*comb(l,v)*factorial(v)
    return F(total**2,prod(map(factorial,(i,j,k,l))))


@lru_cache(None)
def coeff(ids):
    x=sum(hermites(*t) for t in product(*(groups[i] for i in ids)))
    return 1+isqrt((x.numerator-1)//x.denominator)


def even_odd(x,y,z,w):
    # x,y are the even <=4 and 6 norms, z,w the odd <=5 and 7 norms.
    even=sum(a*x**i*y**(4-i) for i,a in enumerate(e4))
    odd=sum(a*z**i*w**(4-i) for i,a in enumerate(o4))
    cross=sum(a*x**i*y**(2-i)*z**j*w**(2-j) for i,j,a in c4)
    return even+odd+cross


e4=[comb(4,i)*coeff((0,)*i+(1,)*(4-i)) for i in range(5)]
o4=[comb(4,i)*coeff((2,)*i+(3,)*(4-i)) for i in range(5)]
c4=[(i,j,2*comb(2,i)*comb(2,j)*coeff((0,)*i+(1,)*(2-i)+(2,)*j+(3,)*(2-j)))
    for i in range(3) for j in range(3)]


def ceil(x):
    return -((-x.numerator)//x.denominator)


def bound(rho6,rho7,steps=2048):
    # Cover all normalized (y,z,w). Use the largest compatible upper x.
    # Priority queue always holds a cover, so early exit is conservative.
    q=[]
    def put(lo,hi):
        r=scale**2-sum(i*i for i in lo)
        if r<0:
            return
        x=isqrt(r)
        if x*x<r:
            x+=1
        b=even_odd(x,*hi)
        heappush(q,(-b,lo,hi))
    put((0,0,0),(min(scale,ceil(scale*F(rho6))),scale,min(scale,ceil(scale*F(rho7)))))
    for _ in range(steps):
        _,lo,hi=q[0]
        i=max(range(3),key=lambda j:hi[j]-lo[j])
        if hi[i]-lo[i] <= 1:
            break
        heappop(q)
        c=(hi[i]+lo[i])//2
        put(lo,hi[:i]+(c,)+hi[i+1:])
        put(lo[:i]+(c,)+lo[i+1:],hi)
    return ceil(F(-q[0][0],scale**4))


def plan(b,rms_limit,rms_pilot,log_price=8):
    # Forecast only: substitute an anticipated empirical second moment.
    u=1-(F(rms_pilot)/F(rms_limit))**2
    assert u>0
    return 1+int(2*log_price*b/u**2)


def test(b,rms_limit,empirical_upper,n,log_price=8):
    # empirical_upper must include all numerical guard charges.
    u=1-F(empirical_upper)/F(rms_limit)**2
    return u>0 and n*u*u>2*log_price*b


def run():
    print('even odd cross',e4,o4,c4)
    for m in [7,6]:
        print('holomorphic degree, ratio',m,comb(2*m,m))
    for x in [60,65,68,70,75,80,90]:
        r=F(21,x)
        k=bound(r,r)
        print('threshold in .001, B, predicted N at .034',x,k,plan(k,x,34))
    print('top N at .01373 for .021',plan(comb(14,7),'.021','.01373'))


if __name__=='__main__':
    run()
