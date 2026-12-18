"""Analytic partition lower bound. Exact Wick contractions of two and three vertices."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict,Counter
from functools import lru_cache
from mpmath import iv
from math import isqrt,factorial
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parent
R=iv.mpf
Z2=F('1.2929168')
def rr(x):
    y=F(x)
    return R(y.numerator)/y.denominator
def wick(i,j,k):
    a=(i+j-k)//2
    b=i-a
    c=j-a
    assert b+c==k and min(a,b,c)>=0
    return F(factorial(i)*factorial(j)*factorial(k),factorial(a)*factorial(b)*factorial(c))
def sums(c,K):
    # q is the spectral covariance.
    q={i:1/(v+c) for i,v in K.items()}
    m=sum(q.values())
    B=(c-1)/2-m/4
    s=defaultdict(F)
    def diff(i,j):return tuple(x-y for x,y in zip(i,j))
    for i,j in product(q,repeat=2):s[diff(i,j)]+=q[i]*q[j]
    h2=sum(x*x for x in q.values())
    h3=sum(x**3 for x in q.values())
    c3=sum(q[i]**2*q[j]*s[diff(i,j)] for i,j in product(q,repeat=2))
    u=F(-1,24)
    v=2*B*B*h2+24*u*u*sum(x*x for x in s.values())
    t=(wick(2,2,2)*B**3*h3+3*wick(2,2,4)*B*B*u*h2*h2+
       3*wick(2,4,4)*B*u*u*c3+wick(4,4,4)*u**3*sum(x**3 for x in s.values()))
    return m,v,t
def det(c,K):
    return iv.exp(sum(n*iv.log((k+R(2))/(k+rr(c))) for k,n in Counter(K.values()).items())/2)
def bound(c,K):
    m,v,t=sums(c,K)
    mean=(c-1)*m/2-m*m/8
    val=iv.exp(rr(mean))*det(c,K)*rr(1+v/2+t/6)
    return val,m,v,t
@lru_cache(None)
def verify():
    assert __debug__
    iv.dps=50
    K={i:9*sum(t*t for t in i) for i in product(range(-3,4),repeat=3) if sum(t*t for t in i)<=9}
    assert len(K)==123
    val,m,v,t=bound(F('2.8'),K)
    print('covariance trace, variance, third moment',rr(m),rr(v),rr(t))
    print('Z_2 analytical lower',val.a)
    assert val>rr(Z2)
    for k in (F('1.6'),F('2')):
        print('normalizer, lower',k,(rr(Z2)/det(k,K)).a)
    return Z2
def scale(data):
    """Only for reprice_arc.collect(), before adding the one-step transfer."""
    lo=verify()
    assert set(data)=={k+str(i) for k in ('even','odd') for i in (0,1,8)}
    out={}
    for key,v in data.items():
        assert isinstance(v,F) and v>0
        # T.far is a true physical moment already. Never scale its price twice.
        far=F('5.083e-10')
        assert v*v>far
        y=(v*v-far)*F('1.273')/lo+far
        s=isqrt(y.numerator*10**30//y.denominator)
        q=F(s+(s*s*y.denominator<y.numerator*10**30),10**15)
        assert q*q>=y and 0<q<v
        out[key]=q
        print('input, adjusted',key,float(v),float(q))
    return out
def collect():
    import sys
    sys.path.insert(0,str(root/'perimeter_curved'))
    import reprice_arc
    assert Path(reprice_arc.__file__).resolve()==root/'perimeter_curved/reprice_arc.py'
    return scale(reprice_arc.collect())
def example():
    pairs=[(F('.000104448450122'),F('.000222064560354'))]*2+[(F('.000108313783777'),F('.000231954846607'))]
    data={k+str(i):x for i,row in zip((0,1,8),pairs) for k,x in zip(('even','odd'),row)}
    print(scale(data))
if __name__=='__main__':
    import sys
    if sys.argv[1:]==['--full']:print(collect())
    else:example()
