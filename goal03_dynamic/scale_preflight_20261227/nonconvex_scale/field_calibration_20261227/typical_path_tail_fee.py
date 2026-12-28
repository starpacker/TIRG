"""Strict actual stationary radial path tail bound; fixed original T=4*.004.
Math only, no acquisitions. Rational exp(-x) upper via reciprocal of finite positive Taylor sum."""
from fractions import Fraction as F
from decimal import Decimal,localcontext,ROUND_CEILING
import json
c=F(4757,30000);gamma=c/24;theta=9*gamma/10;T=F(16,1000)
def e_minus_upper(x,N=512):
    assert x>=0
    term=total=F(1)
    for k in range(1,N+1):
        term=term*x/k;total+=term
    return 1/total
def fmt(q):
    with localcontext() as ctx:
        ctx.prec=18;ctx.rounding=ROUND_CEILING
        return str(Decimal(q.numerator)/Decimal(q.denominator))
rows=[]
for R in range(3,7):
 M=e_minus_upper(39*theta*R**3)*(684*theta*R**5+152*theta*R**2+109744*theta**2*R**5)
 ev=1+1/(40*(gamma-theta)*R**3)
 for a in (22,23,24):
    p=e_minus_upper(theta*R**3*(a*a-400))*(ev+T*M)
    rows.append(dict(R=R,threshold=a,T=str(T),M_R_upper=fmt(M),EV_upper=fmt(ev),path_probability_upper=fmt(p),signed_leak_upper=fmt(2*p)))
print(json.dumps(dict(scope='actual stationary broad physical parameter package, entire latent path radial exceedance; exact rational bounds; no camera critical typicality or finite-gap contrast',theta=str(theta),exp_taylor_terms=513,rows=rows),indent=2))
