"""Whole Cauchy length and a stationary midpoint. All certificates rational."""
from fractions import Fraction as F
from pathlib import Path
import sys,json
from functools import cache
from math import ceil, factorial
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'static_tail'))
from check import gauss,shift,mul,archives
assert __debug__
def read(k):return json.loads((here.parent/(k+'.json')).read_bytes())
def up(t):
    n=ceil(t*10**23)
    return f'{n//10**23}.{n%10**23:023d}'
def down(t):return up(F(int(t*10**23),10**23))
def rt(x,n=2,lo=False):
    assert x>=0
    s=10**18
    v=ceil(x*s**n)
    a,b=0,1<<((v.bit_length()+n-1)//n)
    if not v:return F()
    while b-a>1:
        c=(a+b)//2
        if c**n>=v:b=c
        else:a=c
    assert a**n<v<=b**n
    return F(a if lo else b,s)

r=F('2.974')
k=F('.24')
b=F('9.5')
m=F('.33624')
lam=F('.00165')
p=F(19,8)
a=F('.128')
cp=F('.00150')
cr=F('.449')

def shifts():
    # Old event count <=1, on the same first 20000 rows.
    prob=F('.00047')
    assert 1100*99953**19999*(99953+20000*47)<100000**20000
    q=F('3.30')
    y=q*q/2
    assert F('.3989')*q/(1+q*q) > prob*(sum(y**j/factorial(j) for j in range(81))+2*y**81/factorial(81))
    # .3 T0 charged to Y, remaining T0/1.2 on Omega paid out of midpoint damping
    assert (F('2.864')*F('1.2')*72*lam)**2*6>1
    for j in (0,9,18,27,36,45,54,72,81):
        assert 1+F('.66871')*j-F('2.864')*(j in [9,18,45])>=m*(r+j)
    w=[F(),F('.83'),F('.034')]
    z=[F(),F('.4'),F('.0201')]
    en=[F()]*5
    for j in (0,9,18,27,36,45,54,72,81):
        row=[F()]*5
        row[1]=F('.02')*(F('2.029')*j if j else 2)
        if j in (9,18,45):row[1]+=F('.095')*(j+r)
        for i in range(3):
            row[i]+=w[i]*(F('.02')*j+F('.81')+F('5.2')/6)+3*F('1.3')*z[i]
        for i,(f,g) in enumerate(zip(mul(w,w),mul(z,z))):row[i]+=f/6+3*g
        en=[max(x,y) for x,y in zip(en,row)]
    T=shift(en,F('1.6'))
    T[0]=b
    c=mul(T,T)
    c[0]-=b*b
    assert min(c)==0
    return gauss(q+F('1.6'),c)
def factors(d):
    return F(3,4)*rt(d/(4*cp),3), F(5,6)*rt(d/(6*cr*r**6),5)
def far():
    # For dx > 2b, z=u^4 >= (2b r/d)^2, derivative after maximizing b' is negative.
    d=1-a
    A,E=factors(d)
    z=(2*b*r/d)**2
    assert A*rt(1/z**2,3)/3+F(9,10)*E*rt(1/z,10) < m/r-d/(4*r*r)
def peak(d):
    if not d:return F()
    A,E=factors(d)
    H=b/r-k
    D=m/r
    # Maximize A z^(1/3) + E z^(9/10) + H sqrt(z) - D z.
    def data(z):
        return [A*rt(z,3),E*rt(z**9,10),H*rt(z)]
    def slope(z):
        x,y,w=data(z)
        return x/3+F(9,10)*y+w/2-D*z
    l,u=F(),F(10000)
    assert slope(u)<0
    for _ in range(22):
        mid=(l+u)/2
        if slope(mid)>0:l=mid
        else:u=mid
    x,y,w=data(u)
    assert x/3+F(9,10)*y+w/2<=D*u
    return max(d*d/(4*cp*(4*k)**2),d*(2*x/3+y/10+w/2))

def support(t):
    # Global lower affine support for the convex conjugate using a rational contact value.
    B=F(359)
    n=p.numerator
    v=rt((1-t)**p.denominator,n-p.denominator)
    assert 0<=v<=1
    s=B*(1-v)
    return s,B*(1-rt(v**n,p.denominator))/p
@cache
def endpoint(t):return peak(t-a)
def cells(l=a,u=F(1),depth=0):
    c=(l+u)/2
    x,f=support(c)
    q=min(f-(1-t)*x-endpoint(t) for t in (l,u))
    # At S>358, the lost conjugate at t=1 is 359^(1-p)/p.
    if u==1:q-=F(1,500)
    if q>0:yield q
    else:
        assert depth<19,(l,u,float(q))
        yield from cells(l,c,depth+1)
        yield from cells(c,u,depth+1)
def run():
    assert p>2 and (500/p)**p.denominator < 359**(p.numerator-p.denominator)
    upper=read('static_tail/checked')
    n,_,_,cap=archives()
    assert n==320000 and cap<F(upper['cap_interval'][1])
    over=shifts()
    far()
    margin=list(cells())
    log=cap/(359-cap)
    statistic=359*(log-F(7,n)*(1-1/p))
    P4=F(upper['same_statistic_inversion']['p4'])
    R6=F('.000832')
    total=(statistic+cp*P4+cr*R6+over)/(1-a)
    sign=F('.72')*lam*(F(upper['threshold'])-total)
    six=F(read('free_mean/account')['six_zero_dynamic_upper'])
    ph=read('zero_bridge/physical')
    part=F(ph['curvature_fraction_retained'])*sign+F(ph['Y_and_powers_lower'])-six
    return dict(n=n,center_quantile='3.30',p=str(p),cp=str(cp),cr=str(cr),a=str(a),
         cells=len(margin),margin=down(min(margin)),overshoot=up(over),product=up(statistic),
         P4=up(cp*P4),R6=up(cr*R6),S_upper=up(total),K00_lower=down(sign),
         J6_net_lower=down(sign-six),physical_partial_lower=down(part),
         full_sign=None,gate_D=False,reopen=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
