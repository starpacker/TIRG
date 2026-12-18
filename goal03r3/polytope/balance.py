"""One pair of posterior weights controls mixed directions and the two sign-specific directions."""
from fractions import Fraction as F
from functools import lru_cache
from mpmath import iv
from pathlib import Path
import sys,json
iv.dps=48
R=iv.mpf
def r(v):return R(v.numerator)/v.denominator
def phi(x):return ((1+x)*iv.log(1+x)+(1-x)*iv.log(1-x))/2
def tanh(x):
    q=iv.exp(-2*x)
    return (1-q)/(1+q)
def K(x):return x*iv.log((1+x)/(1-x))
@lru_cache(None)
def validate(kink=280):
    assert kink in (280,285,290,295,300) and __debug__
    t0=R(kink)/200
    x=tanh(t0)
    C=K(x)/phi(x)
    # B for conditional sign information, D for the direction loss in the sign mixture.
    b0,d0={280:('5.27427','4.0727'),285:('5.31638','4.1047'),
           290:('5.35907','4.1372'),295:('5.40236','4.1702'),
           300:('5.44622','4.2036')}[kink]
    B,D=F(b0),F(d0)
    b,d=r(B),r(D)
    cut=R('.4')
    v0=(b-C)*phi(x)
    f=lambda x:b*phi(x)-K(x)
    assert 5<C<b and 0<cut<x and f(cut)>v0>0
    assert b-K(cut)/phi(cut)>R('.6')
    price=v0/2-v0**2/(8*b)
    lam=1/(iv.exp(R('1.37'))-1)
    assert 0<lam<1 and 2+1/lam<5
    assert b*phi(cut)/cut**2-d*(1+2*lam)/(2*(1+lam))<R('.3')
    T=R('1.74')
    c=lambda u:(iv.exp(u)+iv.exp(-u))/2
    def v(t):return iv.sqrt(1+2*lam+(lam*c(t))**2)-lam*c(t)
    assert b*iv.log(2)-d*(1-1/c(R(6)))<0
    # Both branches have absolute second derivative bounded by 28 in the log half-odds.
    assert b+5*d<28
    smallest=R(1)
    for j in range(3001):
        u=R(j)/500
        Dv=1-v(min(T,u))/c(u)
        y=b*(u*tanh(u)-iv.log(c(u)))-d*Dv
        smallest=min(smallest,(price-y).a)
    assert smallest>R(28)/(8*500**2)
    print('posterior kink, C, B, D, cost, minimum grid gap',kink,float(C.b),float(B),float(D),float(price.a),float(smallest))
    return B,D,C
def bound(tails,even,kappa):
    b,d,C=validate(int(tails['kink100']))
    assert tails['kink100']==int(tails['kink100'])
    assert C.b<=r(tails['coefficient'])+R('1e-40')
    assert r(tails['coefficient'])<C.a+R('1e-35')
    out=d*even+b*kappa+tails['offset']
    assert 0<out<tails['upper_b']
    print('joint posterior B, comparison, reduction',float(out),float(tails['upper_b']),float(tails['upper_b']-out))
    return dict(sign_coefficient=b,mixture_coefficient=d,upper_b=out)
if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(root))
    from population import convert
    validate()
    if len(sys.argv)>1:
        v=convert(json.loads((root/sys.argv[1]).read_text('utf-8').splitlines()[-1]))
        for prefix in ('','basic_'):
            bound(v[prefix+'tails'],v['upper']['even'],v['orbit'][prefix+'kappa'])
