"""Secondary direct normal integration and residual-circle checks (diagnostic)."""
import math
import numpy as np
from scipy.integrate import quad_vec
from endpoint import H
from scipy.optimize import minimize_scalar

def integ(u):
    l=.043
    s0=math.sqrt(2*l)
    k=1.07
    m=1+(u*u-.042764)/2
    def integrand(z):
        a=math.exp(-l)*math.cosh(s0*z)
        b=math.exp(-l)*math.sinh(s0*z)
        w=max(0.,m*a+u*b-k)
        return math.exp(-z*z/2)/math.sqrt(2*math.pi)*w*np.array([w,2*a,2*b])
    # Independent breakpoint construction by hyperbolic rotation.
    w=k*math.exp(l)/math.sqrt(m*m-u*u)
    d=math.atanh(u/m)
    roots=[] if w<=1 else [(sign*math.acosh(w)-d)/s0 for sign in (-1,1)]
    return quad_vec(integrand,-14.,14.,points=roots,epsabs=1e-13,epsrel=1e-13)[0]

def probe():
    maxdist=0
    mingap=math.inf
    n=0
    for i in range(-80,81):
        q=H.R(i)/40
        r=H.moment(q)
        u=i/40
        v=integ(u)
        for x,y in zip(r,v):
            maxdist=max(maxdist,float(x.a)-y,y-float(x.b))
        cost=v[0]+.28*(v[1]-.025)**2+.50*v[2]**2
        mingap=min(mingap,.000955+.037*u**2+.311*u**4+.117*u**6-cost)
        n+=1
    print('Independent quadratures, max interval miss, min sampled margin',n,maxdist,mingap)
    assert maxdist<5e-12 and mingap>1e-5

def circle():
    a=math.cosh(.086)+1/(4*.28)+(1+1/.6)*(math.cosh(.45)-math.cosh(.086))
    b=math.sinh(.086)+1/2+(1+1/.6)*(math.sinh(.45)-math.sinh(.086))
    de=.001375+math.sqrt(.01569**2*.007452/4+.00587/576)
    do=math.sqrt(.004655/36+.03138**2*.042764/4)
    N=.023057585
    J=float(H.occupation().b)
    r=float(H.radius(H.R('.023057585')))
    def loss(t):
        return -(a*(de+N*math.cos(t))**2+b*(do+N*math.sin(t))**2)
    value=-minimize_scalar(loss,bounds=(0,math.pi/2),method='bounded').fun
    x=.042764
    extra=max(0,x*(.025/2+a*x/4-.037))
    fee=math.sqrt(.000955+.037*x+.311*.007452+.117*.004655+extra+value+3.2*J)
    print('Circle cost, direct radius, certified radius',value,fee,r)
    assert 0<=r-fee<=5e-5
if __name__=='__main__':
    probe()
    circle()
