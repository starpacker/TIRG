"""Four-point exact algebra and independent lognormal quadrature. No sampling."""
from pathlib import Path
from math import exp,log,sqrt,pi,atanh
from itertools import product
from scipy.special import ndtr
from scipy.integrate import quad
import json

def J(x):return x*atanh(x)+log(1-x*x)/2
def K(x):return 2*x*atanh(x)
def entropy(p,q):
    return sum(u*log(u/v) for u,v in zip(p,q))

def states(t,x,y,C=5.49):
    h=2*t-1
    r=t*x+(1-t)*y
    p=[t*(1+x)/2,t*(1-x)/2,(1-t)*(1+y)/2,(1-t)*(1-y)/2]
    q=[p[1],p[0],p[3],p[2]]
    e=[(a+b)/2 for a,b in zip(p,p[2:]+p[:2])]
    k=entropy(p,e)
    g=lambda x:min(K(x),C*J(x))
    value=C/.99996*(k+.988*(1-sqrt(1-r*r)))-t*g(x)-(1-t)*g(y)
    assert value>=-1.e-12
    return max(abs(entropy(p,q)-t*K(x)-(1-t)*K(y)),abs(k-J(h)-t*J(x)-(1-t)*J(y)+J(r)))

def check():
    grid=[-.999,-.98,-.9,-.45,-.09,-.001,0,.001,.09,.45,.9,.98,.999]
    err=max(states(t,x,y) for t,x,y in product((.001,.25,.489,.5,.511,.75,.999),grid,grid))
    print('four-state identities',err)
    assert err<1e-12
    data=json.loads(Path(__file__).with_name('report.json').read_text())
    error=[]
    for row in data['grid']:
        s=row['i']/100
        l=row['j']*.00064
        A=row['k']/100
        a=log(A*(1-exp(-1/A)))
        b=a+1/A
        t=exp(s/2-l)
        v=sqrt(2*l)
        def fn(u):
            z=(s/2+u)/v
            w=(s/2-u)/v
            return A*(exp(-u)*(ndtr(v-z)-exp(s)*ndtr(-w-v))+t*(ndtr(-w)-ndtr(-z)))
        direct=quad(fn,a,b,epsabs=1e-17)[0]
        error.append(abs(direct-row['normal']))
    print('Gaussian strikes',len(error),'max absolute discrepancy',max(error))
    assert max(error)<1.e-13
    for kind in ('JS','affinity'):
        for u in [3.1,3.45,3.85]:
            def terms(s):
                z=exp(-s)
                if kind=='JS':return (1+z)*log(2/(1+z))-s*z,z*(s-log(2/(1+z))),z/(1+z)
                return (1-sqrt(z))**2,sqrt(z)*(1-sqrt(z)),sqrt(z)/2
            c=u*(1-exp(-u))/terms(u)[0]
            m=1+(u-1)*exp(-u)-c*terms(u)[1]
            for y in (u+.001,u+1,7.,35.):
                direct=y*(1-exp(-y))-c*terms(y)[0]
                calc=m*(1-exp(u-y))+quad(lambda s:(1-exp(s-y))*(1+exp(-s)-c*terms(s)[2]),u,y)[0]
                assert abs(direct-calc)<1.e-11
    print('call identities passed')
if __name__=='__main__':check()
