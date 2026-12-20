"""Signed exposure defect, linear comparison projected by the *physical* drift.
All interval endpoints in the calculation are rational. No trajectory input."""
from fractions import Fraction as F
from math import factorial
from itertools import product
import json
from pathlib import Path
from coercive import cert, top

class I:
    def __init__(self,a,b=None):
        self.l,self.u=(F(a),F(a if b is None else b))
        assert self.l<=self.u
    def __neg__(self):
        return I(-self.u,-self.l)
    def __add__(self,r):
        if not isinstance(r,I): r=I(r)
        return I(self.l+r.l,self.u+r.u)
    __radd__=__add__
    def __sub__(self,r):
        return self+-r
    def __rsub__(self,r):
        return -self+r
    def __mul__(self,r):
        if not isinstance(r,I): r=I(r)
        p=[x*y for x,y in product([self.l,self.u],[r.l,r.u])]
        return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self,r):
        return self*(1/F(r))
    def out(self):
        assert self.u-self.l<F('1e-26')
        return [top(self.l,24,True),top(self.u,24)]
def avg(s,t):
    # integral of exp(-[(1-tau)s+tau t]) on [0,1]
    assert 0<=s<=F('1.25') and 0<=t<=F('1.25')
    def term(n):
        return (-1)**n*sum(s**j*t**(n-j) for j in range(n+1))/factorial(n+1)
    u=sum(term(n) for n in range(29))
    return I(u+term(29),u)
def solve():
    assert __debug__
    h=F('0.004')
    qa,qd,qc=[k+F('2.974') for k in (9,18,45)]
    Q=qa+2*qd+qc
    # rows of (a,d,ad,d^2); g also carries c
    deg=[(1,0),(0,1),(1,1),(0,2)]
    rates=[qa*a+qd*d for a,d in deg]
    W=((6,-4,1),(-4,1,0),(1,0,0))
    poles=[(0,1,3,1),(2,1,1,0),(0,3,1,0)]
    def hh(i,j):
        return sum(W[u-1][v-1]*avg(u*h*rates[i],u*h*(Q-rates[i]))*avg(F(),v*h*rates[j])
                   for u,v in product(range(1,4),repeat=2) if W[u-1][v-1])
    df=[I(0),I(0)]
    init=[F(),F()]
    for k,l,r,s in poles:
        for i,j,v in [(k,l,r),(l,k,-r)]:
            assert rates[i]+rates[j]+qc+s*qd==Q
            for m in (0,1):
                b=-v*rates[j]*deg[i][m]/3
                init[m]+=b
                df[m]+=b*(1-hh(i,j))
    assert init==[-2*qd,2*qa]
    A,D=df
    y=(A+qd*D/qa)/Q
    x=D/qa-2*y
    z=qa*y
    for a in [-qd*x+qc*y+z-A, qa*x+2*z-D, z-qa*y]:
        assert a.l<=0<=a.u and a.u-a.l<F('1e-26')
    assert 0<x.l<x.u<1 and y.u<0
    limit=F('0.00135534')
    data=json.loads((Path(__file__).resolve().parents[1]/'t228/checked.json').read_bytes())
    assert F(data['T228_abs_upper'])<limit
    m=(1-x.u/2)*F('5.4e-6')+F('1.44')*y.l*limit
    assert m>F('3.7e-6')
    e=cert()
    return dict(A=A.out(),D=D.out(),x=x.out(),y=y.out(),z=z.out(),
        static_228_absolute_input=str(limit),
        static_228_cost_upper=top(-F('1.44')*y.l*limit,23),
        static_part_lower=top(m,23,True),
        sufficient_D_inverse_norm_strict=top(m/F(e['weighted_curl_dual_upper']),23,True),
        sufficient_L2_norm_strict=top(m/F(e['uniform_L2_price']),23,True),
        sufficient_one_form_L2_strict=top(m/F('1.278'),23,True),
        true_remainder=None,verified_A_positive=False)
if __name__=='__main__':
    print(json.dumps(solve(),indent=2))
