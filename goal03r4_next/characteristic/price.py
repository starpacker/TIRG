"""Gaussian all-accepted Jensen envelope. Static contraction pricing, no trajectories."""
import numpy as np
from itertools import product
from scipy.signal import fftconvolve
from scipy.special import pdtr
from math import exp
modes=np.array([k for k in product(range(-3,4),repeat=3) if sum(i*i for i in k)<=9])
assert len(modes)==123
dot=9*modes@modes.T
q=1+np.diag(dot)
h=.001
def grid(c):
    z=np.zeros((7,)*3)
    z[tuple((modes+3).T)]=c
    return z
def corr(a,b):
    return fftconvolve(a,b,mode='full')
def pick(table,u):
    return table[tuple(np.moveaxis(u+len(table)//2,-1,0))]
def tri(c,a):
    k=grid(c)
    m=grid(np.ones_like(c))
    ll=corr(k,k)
    t=pick(corr(ll,k),modes)
    return np.dot(t,t)
def price(b):
    w=q+b
    a=1-h*w
    c=1/(w*(1-h*w/2))
    V=c.sum();U=np.dot(c,q)
    S=modes[:,None,:]+modes[None,:,:]
    T=modes[:,None,:]-modes[None,:,:]
    chi=(S*S).sum(-1)<=9
    assert len(np.unique(np.array([v for v in S.reshape(-1,3)]),axis=0))<2200
    k=grid(c)
    m=grid(np.ones_like(c))
    j=corr(k,m)
    r=pick(corr(k,j),modes)
    B2=V*(V/2-b)**2+r@c/6
    F2=(U-V)**2+2*np.sum(chi*(dot**2)*np.outer(c,c))
    drift=16*h*(B2+.02**2*F2)
    v=3.8
    init=.5*np.sum(q*c-1)+V**2/8+v**2/24-.5*np.log((q+v/6)*c).sum()
    A2=q*q+q*V+U+.75*V*V+.5*r
    L2=4*np.sum(A2**2*c*c*(1-a*a))
    L4=0.
    # Triples; enforce fourth index by momentum.
    for l,p in enumerate(modes):
        e=-p-S
        i=np.flatnonzero((e*e).sum(-1)<=9)
        x,y=np.unravel_index(i,e.shape[:2])
        z=e[x,y]
        C=c[l]*c[x]*c[y]*pick(k,z)
        q4=1+9*(z*z).sum(-1)
        A4=(q[l]+q[x]+q[y]+q4)/12+V/6
        A4+=(pick(j,S[x,y])+pick(j,p+modes[x])+pick(j,p+modes[y]))/12
        L4+=48*np.sum(A4**2*C*(1-a[l]*a[x]*a[y]*(1-h*(q4+b))))
    # Keep a one-indicator upper bound on the squared degree-six kernel.
    L6=2*720/36**2*(tri(c,a)-tri(c*a,a))
    P=2*c*(1+a)
    d=2*c*(1-a)
    l=grid(d)
    T2=(9*d.sum()**2*np.dot(P,d)+6*P@pick(corr(l,corr(l,l)),modes))/24**2
    assert min(L2,L4,L6,T2)>0
    D2=T2+(h/4)**2*(L2+L4+L6)
    gate=32*np.sqrt(D2)
    cost=gate+init+drift
    print('shift',b,'mean initial, drift, gate, total, exp',*[float(x) for x in (init,drift,gate,cost,exp(cost))])
    print('D2 parts (upper)',*[float(x) for x in ((h/4)**2*L2,(h/4)**2*L4,(h/4)**2*L6,T2,D2)])
    return cost
if __name__=='__main__':
    for b in (0,1,1.6,2,2.8):price(b)
    for lam in [17,24,32,40]:
        n=lam+(lam%2)
        print('cutoff, Taylor order, factor, additive to E incl .25 trial',lam,n,1/pdtr(n,lam),1.25**2*exp(-lam)/4)
