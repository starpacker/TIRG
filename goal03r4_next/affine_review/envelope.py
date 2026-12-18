"""Exact-rational independent check of the corrected envelope and pure cubic moment."""
from fractions import Fraction as F
from math import isqrt, comb, prod, factorial
from functools import lru_cache
from itertools import product
coeff=tuple(map(F,['.36','.92','.79','.125','.055','.17','.26']))
def isup(x):
    k=10**8
    return F(1+isqrt(x.numerator*k*k//x.denominator),k)
def box(a,b,c,d,outside=False):
    T=F(30) if outside else min(max(F('3.6'),a+c*c),b+d*d)
    u=T*F('.15')-T*T/48
    # e^u <= (1-u/64)^-64, u<64
    half=(1-u/64)**(-64)
    t=d
    r=b
    q=1+a/2
    l=F('.16801')+F('.03133')*r
    A=F('.008755')
    B=l*l/(2*q)
    y=t*(l+A*t*t)
    C=t*r/3
    J=max(abs(d*d-2*a),abs(c*c-2*b))*d/6
    f=isup(r)/6
    const=F('.0223')+F('.00436')*r+B+l*A*t**4+A*A*t**6/2+y**4/24+B*((J*C+3*f*(J+C)+18*f*f)/q+t**4/6)
    linear=F('.016')*l*t+A*t**3+y**3/6+(J+3*f)*l/q
    return [half*z for z in [const,linear,F(1,2)+y*y/4,y/6,F(1,24),B*(t+(C+3*f)/q),l/q]]
def boxes():
    stack=[(F(0),F(30),F(0),F(6),0)]
    maxima=box(*stack[0][:-1],True)
    assert all(x<y for x,y in zip(maxima,coeff))
    count=[0]*40
    while stack:
        a,b,c,d,n=stack.pop()
        vals=box(a,b,c,d)
        if all(x<y for x,y in zip(vals,coeff)):
            maxima=list(map(max,maxima,vals));count[n]+=1
        elif b-a>4*(d-c):
            mid=(a+b)/2
            stack.extend([(a,mid,c,d,n+1),(mid,b,c,d,n+1)])
        else:
            mid=(c+d)/2
            stack.extend([(a,b,c,mid,n+1),(a,b,mid,d,n+1)])
    assert sum(F(v,2**k) for k,v in enumerate(count))==1
    print('rational cells and maxima',sum(count),*map(float,maxima))
def residual(poly,cap,cost):
    p=[sum(x*y for i,x in enumerate(poly) for j,y in enumerate(poly) if i+j==k)
       for k in range(2*len(poly)-1)]
    def g(t):return 16*cap-sum((16-k)*z*t**k for k,z in enumerate(p))
    lo,hi=F(0),F(4)
    assert g(lo)>0>g(hi)
    for j in range(40):
        t=(lo+hi)/2
        if g(t)>0:lo=t
        else:hi=t
    fee=(sum(z*hi**k for k,z in enumerate(p))-cap)/lo**16
    price=fee*F('4.95e-8')
    assert price<cost
    print('positive-part ratio peak, factor, price, allowance',float(lo),float(fee),float(price),float(cost))

# Keep counts of vertices with 1,2,3 incident legs left.
@lru_cache(None)
def updates(state,left):
    if left<0:return ()
    if not left:return ((state,1),)
    out=[]
    for k,n in enumerate(state):
        if n:
            y=list(state)
            y[k]-=1
            if k>0:y[k-1]+=1
            for a,b in updates(tuple(y),left-1):out.append((a,b*n*(k+1)))
    return tuple(out)
@lru_cache(None)
def contractions(state,p):
    if not any(state):return 1
    best=[]
    for k,n in enumerate(state):
        if not n:continue
        y=list(state);y[k]-=1
        # Labelled left legs of a vertex may hit the same neighbour repeatedly.
        # Vertices with no remaining legs are dropped with norm factor 1000.
        subtotal=sum(b*contractions(a,p)*1000**(sum(y)-sum(a)) for a,b in updates(tuple(y),k+1))
        best.append(subtotal*(p if k<2 else 1000))
    return min(best)
def wick():
    unit=contractions((0,0,16),1000)
    # Single real coordinate He_3(Z)=Z^3-3Z.
    exact=sum(comb(16,k)*(-3)**(16-k)*prod(range(1,16+2*k,2)) for k in range(17))
    assert unit==exact*1000**16
    ratio=F(contractions((0,0,16),118),1000**16*6**8)
    bound=ratio*F('.004833')**8
    print('unit diagram count, flat factor, 16th moment price',exact,float(ratio),float(bound))
    assert bound<F('4.95e-8')
if __name__=='__main__':
    assert __debug__
    boxes()
    wick()
    residual(coeff[:5],F(6),F('8.42e-9'))
    residual(coeff[5:],F('.25'),F('8.85e-12'))
