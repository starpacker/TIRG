"""Deterministic real-ball envelope of the harmonic gate expectation."""
from pathlib import Path
from itertools import product
import numpy as np
here=Path(__file__).resolve().parent
wave=np.array([z for z in product(range(-3,4),repeat=3) if sum(x*x for x in z)<=9])
K=9*(wave**2).sum(1)
Q=K+2.
q=K+2.67010586735269
q2=.00025*q*q
qmax=1.751
h=.001
a=np.sqrt(1-2*h*q)
sig=np.sqrt(2*h)
A=1-h*(K+1.)
def col(x):return x[:,None]
def sq(x):return x.real*x.real+x.imag*x.imag
def mag(x):return col(np.sqrt(sq(x).sum(1)))
def ip(x,y):return col(np.sum(x.real*y.real+x.imag*y.imag,1))
def deltaN(x,G,t):
    # t always has leading singleton axis
    W4=np.sqrt(np.sqrt(np.maximum(0.,6*ip(x,G-x*(K+1.)))))
    higher=.995*.5*W4*t**2+.697/6*t**3
    lead=.5*W4**2*t
    return 1.883*lead+higher,1.598*lead+qmax*higher
def changes(x,G,t):
    """Returns T, G, norm(Q2*m), C. All arrays (n, len(t)), except norm (n,1)."""
    t=np.asarray(t,dtype=float)[None,:]
    d,dw=deltaN(x,G,t)
    m=x-h*G
    nm=mag(m*q2)
    r=np.max(q2*A/np.sqrt(Q))*t
    c=r+h*dw
    T=(2*mag((x-A*m)*(q2/np.sqrt(Q)))+t*np.max(q2*(1-A*A)/Q))*t
    T+=2*h*(nm+r)*d+h*h*d*dw
    B=4*h*(2*nm+c)*c
    return T,B,nm,c
from functools import lru_cache
@lru_cache(None)
def table():
    return np.load(here/'attenuate.npy',allow_pickle=False)
def moments(z):
    # Monotone convex attenuation; upper secant on a uniform squared-radius grid.
    w=np.minimum(512.,64*z)
    i=np.minimum(511,w.astype(int))
    f=w-i
    return tuple(y[i]+f*(y[i+1]-y[i]) for y in table())
def d0(x,G,t):
    """Uniform remainder after first-order Taylor in the two shell-power coordinates."""
    T,B,nm,c=changes(x,G,t)
    L0,_,L2,L4=moments(np.maximum(0.,nm-c)**2)
    C0,C1,C2,_=moments(nm**2)
    second=.5*(L2*T*T+L4*(B*B+8*h*qmax*T*B))
    direct=L0+C0+C1*T+C2*B
    return np.minimum(second,direct)*(1+1e-9)+1e-12
def l_upper(x,y,t):
    """Uniform |delta L| for joint whitening x=q0^-1/2 z1, y=ax+sqrt(.002) z2."""
    t=np.asarray(t,dtype=float)[None,:]
    aa=q2*(1-a*a)/Q
    bb=-sig*q2*a/np.sqrt(Q)
    cc=-sig*sig*q2
    op=np.max(.5*(abs(aa+cc)+np.sqrt((aa-cc)**2+4*bb*bb)))
    grad=2*np.sqrt(mag((x-a*y)*q2/np.sqrt(Q))**2+sig**2*mag(q2*y)**2)
    return (grad+t*op)*t*(1+1e-9)+1e-12
def l_extra(x,y,t,extra):
    """Same, allowing an additional displacement of y bounded in L2 by extra."""
    t=np.asarray(t,dtype=float)
    width=np.max(q2*np.sqrt(a*a/Q+2*h))*t[None,:]
    return l_upper(x,y,t)+(2*mag(q2*y)+2*width+qmax*extra)*extra*(1+1e-9)+1e-12
