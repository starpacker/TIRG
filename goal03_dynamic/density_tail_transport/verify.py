"""Diagnostic at 60 digits. Direct Gaussian integration and nonlinear maximization."""
from pathlib import Path
from fractions import Fraction as F
import json
import mpmath as mp
from charge import heat,cases
mp.mp.dps=60
def value(x):
    x=F(x)
    return mp.mpf(x.numerator)/x.denominator
def direct(r,t):
    a=mp.atanh(r)
    # Full mixture represented by cosh(y) times the centred density.
    # Integrate using the exact two-sided posterior call payoff in logit y.
    u=t*t
    scale=125*mp.exp(-u/2)/(mp.sqrt(2*mp.pi)*t)
    def integrand(z):
        y=a+t*z
        cost=2*((1-r*mp.tanh(y))*t*z-mp.tanh(y)+r)/(1-r)
        return scale*t*cost*mp.exp(-y*y/(2*u))*mp.cosh(y)
    return mp.quad(integrand,[0,1,3,6,11,17,mp.inf])
def support(s,m,lam,e,k):
    if s==0:return 0
    a=s*lam/(lam-s)
    def g(w):return 3*e*w*w
    # Derivative in p vanishes at 2*k*p^3=g(w)*sqrt(m+w).
    # This also imposes 2*k*p^2=a*(1+sqrt(m+w)/p).
    def p(w):return mp.root(g(w)*mp.sqrt(m+w)/(2*k),3)
    left=mp.sqrt(a/(3*e));right=left*100
    assert 2*k*p(right)**2>a*(1+mp.sqrt(m+right)/p(right))
    for _ in range(90):
        w=(left+right)/2
        if 2*k*p(w)**2>a*(1+mp.sqrt(m+w)/p(w)):right=w
        else:left=w
    return a*(mp.sqrt(m+w)+p(w))**2-e*w**3-k*p(w)**4
def run():
    root=Path(__file__).resolve().parent
    marks=json.loads((root/'checked.json').read_bytes())
    m=value(json.loads((root.parent/'density_prefix/flux.json').read_bytes())['mean'])
    for vals in cases:
        r,J,p,q,lam,e,k,C=map(value,vals)
        row=marks[vals[0]];start=mp.mpf(0);flo=1
        for l,b,T in row['intervals']:
            a,z,t=map(value,[l,b,T])
            assert a==start and a<z
            start=z
            f=value(heat(F(vals[0]),F(T)))
            # Compute direct integration at each certified speed.
            g=direct(r,t)
            assert 0<=f-g<mp.mpf('2e-32')
            for s in (a,z):
                flo=min(flo,C+125*s*t*t-g-support(s,m,lam,e,k))
        assert start==1 and flo>=value(row['dual_slack'])
        gap=lambda x:4*J*(x*mp.atanh(x)+mp.log(1-x*x)/2)-2*x*mp.atanh(x)+mp.quad(
            lambda y:4*(x-y)*(y-r)/((1-r)*(1-y*y)**2),[r,x])
        assert gap(p)>=value(row['js_gap']) and gap(q)>=value(row['js_gap'])
        print(vals[0],len(row['intervals']),'cells, slack',mp.nstr(flo,12))
if __name__=='__main__':run()
