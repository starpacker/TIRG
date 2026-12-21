"""Check every time weight by an independent bounded Taylor integral.
Check Gaussian sensor contractions by polynomial expansion.
"""
from pathlib import Path
from fractions import Fraction as F
from math import factorial,comb
from functools import cache
from itertools import product
import json
import sympy as sp
assert __debug__
here=Path(__file__).resolve().parent
data=json.loads((here/'checked.json').read_bytes())
N=28
@cache
def I(x,l,n=0):
    assert abs(x)*max(l+1,1)<2
    return sum(x**k*F((l+1)**(k+n+1)-l**(k+n+1),factorial(k)*(k+n+1)) for k in range(N+1))
@cache
def E(x):
    assert abs(x)<2
    return sum(x**k/factorial(k) for k in range(N+1))
def time(row):
    rate=lambda w:sum((9,18,45)[t]+F('2.974') for t in row[w])*F('.004')
    a,b,c=map(rate,['i','j','g'])
    W={(1,1):6,(1,2):-4,(2,1):-4,(1,3):1,(3,1):1,(2,2):1}
    # Direct decomposition into strips by branch lengths.
    D=A=B=C=H=0
    for l in range(3):
        x=sum(F(k,u)*E(-a*u)*I(-b*v,0) for (u,v),k in W.items() if u>l)
        D+=x*I(a-b-c,l)
        A+=abs(x)*I(a,l,1)
        for j in range(3):
            y=sum(F(k,u*v)*E(-a*u-b*v) for (u,v),k in W.items() if u>l and v>j)
            z=sum(F(k,u*v)*E(-a*u) for (u,v),k in W.items() if u>l and v>j)
            B+=abs(y)*I(a,l)*I(b,j)
            C+=abs(y)*I(a,l,1)*I(b,j)
            H+=abs(z)*I(a,l,1)
    # Direct rectangle integral of the leading exponential.
    d0=sum(k*E(-a*u)*I(u*(a-b-c),0)*I(-v*b,0) for (u,v),k in W.items())
    assert abs(D-d0)<F(1,10**20)
    for x,y in zip((D,A,B,C,H),row['kernel']):
        assert abs(x-F(y))<F(2,10**18)
def noise():
    # Rows are independent complex Gaussians, each row has a shared central column.
    u,v,n=sp.symbols('u v n',positive=True)
    a,b,c,d,e,f=sp.symbols('a b c d e f')
    variables=(a,b,c,d,e,f)
    wedge=(u*a+n*c)*(v*e-n*f)-(v*b-n*c)*(u*d+n*f)
    def gram(x,k):
        y=sp.Poly(x**k,*variables)
        r=0
        for exp,coeff in y.terms():
            q=coeff**2
            for t in exp:q*=factorial(t)
            r+=q
        return sp.expand(r)
    A=u*u+n*n
    B=v*v+n*n
    det=A*B-n**4
    assert sp.expand(gram(wedge,1)-2*det)==0
    assert sp.expand(gram(f*wedge,1)-2*det-n**2*(A+B-2*n**2))==0
    assert sp.expand(gram(wedge,3)-144*det**3)==0
    x=data['direct_sensor']
    w={(1,1):F(6),(1,2):F(2),(2,1):F(2),(2,2):F(1,4),(1,3):F(1,3),(3,1):F(1,3)}
    z=sum(sum(map(F,r['costs']))*w[r['u'],r['v']] for r in x['rows'])
    assert 0<=z-F(x['RMS'])+F(1,10**18)<F(6,10**17)
def run():
    for r in data['time']['rows']:time(r)
    noise()
    # On |x|<=2 each scalar Taylor remainder <= 8*2^29/29!.
    err=F(8*2**(N+1),factorial(N+1))
    assert err*10**5<F(1,10**15)
    return dict(time_weights=30,leading_rectangles=6,wick_identities=3,replay_guard='1e-15')
if __name__=='__main__':print(json.dumps(run(),indent=2))
