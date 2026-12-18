"""Independent unscaled interval certificate, in probability units at every vertex."""
from functools import lru_cache
from itertools import product
from collections import Counter
from fractions import Fraction as Q
from mpmath import iv
iv.dps=46
R=iv.mpf
E=iv.exp
log=iv.log
sqrt=iv.sqrt
def v(x):
    if isinstance(x,Q):return R(x.numerator)/x.denominator
    return R(x)
def max2(x,y):return (x+y+abs(x-y))/2
def min2(x,y):return (x+y-abs(x-y))/2
lam=1/(E(R('1.37'))-1)
A=1+lam
d=R('3.24')
b=R('4.58')
c=R('4.1')
tau=R('.30')
W=R('.95')
scale=R('3.266')
limit=R('1.65')
T=R('1.74')
Emax=E(c)
c1=c+(Emax-1/Emax)/2
c0=(Emax+1/Emax)/2-1
def phi(x):return ((1+x)*log(1+x)+(1-x)*log(1-x))/2
def atanh(x):return log((1+x)/(1-x))/2
def multiplier(t):
    u=lam*(E(t)+E(-t))/2
    return (1+2*lam)/(sqrt(1+2*lam+u*u)+u)
@lru_cache(None)
def clipping(i):
    x=v(i)
    return (A-sqrt(A*A-(1+2*lam)*x*x),1-multiplier(T)*sqrt(1-x*x))
@lru_cache(None)
def nonlinear(p,q):
    # p and q are exact unscaled nonnegative rationals.
    if q>p:return nonlinear(q,p)
    if not p:return R(0)
    P,Q0=v(p),v(q)
    if q and v(p/q)<=Emax:return (P-Q0)*log(P/Q0)
    assert q==0 or v(p/q)>Emax
    return c1*(P-Q0)-c0*(P+Q0)
@lru_cache(None)
def price(r,y,z):
    # For the same r,y,z the two relative signs can require different supports.
    return (nonlinear((1+r)*(1+y),(1-r)*(1+z))+nonlinear((1+r)*(1-y),(1-r)*(1-z)))/4
@lru_cache(None)
def half(u,t):
    r=v(u);m=v(t)
    return b*(phi(m)+(r-m)*atanh(m))/2,(1-m*r)/sqrt(1-m*m)
@lru_cache(None)
def supports(i,j):
    # Here i and j can each be negative.  Optimize directly in H, then log.
    t=atanh(v(i))
    F=multiplier(min2(abs(t),T))*E(-t)
    floor=max2(R(0),(lam+F)*E(-limit)-lam)
    g=sqrt(1-v(abs(j))**2)
    return F,floor,g
@lru_cache(None)
def direction(rmid,gmid,which):
    r=v(rmid)
    a=[]
    for branch in (1,-1):
        F,floor,g=supports(branch*rmid,gmid)
        multiplicity=(1+which*r)/(1+branch*r)
        H=max2(floor,min2(F,A*E(tau)*multiplicity*g-lam))
        ell=log((lam+F)/(lam+H))
        a.extend((1-H,ell))
    return a[0],a[2],A*E(tau)*(a[1]+a[3])
@lru_cache(None)
def affine(i,im,j,jm,s):
    f,g,h=direction(im,jm,s)
    r=v(i)
    w=half(j,jm)[1]
    return d/2*((1+r)*f+(1-r)*g-(1+s*r)*w*h)
@lru_cache(None)
def chord(i,im):
    m=v(im);r=v(i)
    y=2*m*atanh(m)+2*(r-m)*(atanh(m)+m/(1-m*m))
    return [R(0)]+[W*(y-scale*c) for c in clipping(i)]
def verify_box(box):
    if max(hi for lo,hi in box)<=Q(1,10):return True
    I,J,K=[(lo+hi)/2 for lo,hi in box]
    choices=[set(product(range(3),range(3))) for _ in range(2)]
    for i,j,k in product(*box):
        r=v(i)
        p=(1+r)*half(j,J)[0]+(1-r)*half(k,K)[0]
        a=affine(i,I,j,J,1);f=affine(i,I,k,K,-1)
        tails=chord(i,I)
        test=(a,f,(a+f)/2)
        for sign,cs in zip((1,-1),choices):
            a0=price(i,j,sign*k)-p
            failed=[(x,y) for x,y in cs if not (a0<=tails[x]+test[y])]
            cs.difference_update(failed)
            if not cs:return False
    return True
def verify():
    u=R('.25');r=R('.1')
    C=2*u*atanh(u)/phi(u)
    assert r*2/(1-r)<u and C<b
    assert C*phi(r)<d*r*r*(1+2*lam)/(2*A)
    todo=[(((Q(0),Q(1)),)*3,0)]
    count=Counter()
    while todo:
        box,k=todo.pop()
        if verify_box(box):
            count[k]+=1
            continue
        assert k<15,box
        slices=[[(lo,(lo+hi)/2),((lo+hi)/2,hi)] for lo,hi in box]
        todo.extend((B,k+1) for B in product(*slices))
    assert sum(Q(n,8**k) for k,n in count.items())==1
    print('direct probability-unit interval certificate',sorted(count.items()),'leaves',sum(count.values()))
    print('checked parameters c=4.1, tau=.30, limit=1.65, d=3.24, b=4.58, omega=.95')
if __name__=='__main__':
    assert __debug__
    verify()
