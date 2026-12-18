"""Heuristic exploration on 051/dev only. Arithmetic of prefix norms
was provisional. Not used as an upper bound or in any formal pricing.
The validated method is majorant.py and the relevant pilot is probe.py.
"""
from pathlib import Path
import numpy as np
from scipy.special import ndtr,ndtri
import sys
here=Path(__file__).resolve().parent
base=here.parents[1]
src=base/'research162/state.py'
g={'__file__':str(src)}
exec(src.read_text().split('for j in range(96):')[0],g)
g['params']['workers']=1
sys.path.insert(0,str(base/'research162'))
import cover
from math import comb

def scale(X,h):
    x2,x4,x6,x8,x,G,QG,q,w0,w1,f,a=X
    x2=np.minimum(4.79,x2+h)
    x4=np.minimum(4.79,x4+1.43*h)
    x=np.minimum(15,x+2.05*h)
    x6=np.minimum((x*x4*x4)**(1/3),x6+1.62*h)
    x8=np.minimum((x*x4)**.5,x8+1.76*h)
    dg=9.06*h+2.05*h*x4*x4/2
    G=np.minimum(125+x6**3/6,G+dg)
    QG=np.minimum(82*G,QG+82*dg)
    w0=np.minimum(13.2,w0+.02*np.sqrt(11)*(2*a+h)*h)
    w1=np.minimum(1.68+x4*x4/2,w1+2.05*h*x2)
    q=np.minimum(125,q+9.06*h)
    return x2,x4,x6,x8,x,G,QG,q,w0,w1

def moms(X,h,signed=None):
    x2,x4,x6,x8,x,G,QG,q,w0,w1=scale(X,h)
    p=.246; c=12.99; z=816.942; d=.00228
    r=.001*G
    ri=11.1*r
    dr=.001*QG
    u=q+dr
    m=x+ri
    m2=x2+r; m4=x4+3.34*r; m6=x6+5*r; m8=x8+6.1*r
    t=np.sqrt(.0005)*(w0+.146*w1+.146**2*x2/2+.146**3/6)
    v2=m2**2+p
    v4=m4**4+6*p*m2**2+3*p*p
    v6=m6**6+15*p*m4**4+45*p*p*m2**2+15*p**3
    v8=m8**8+28*p*m6**6+210*p*p*m4**4+420*p**3*m2**2+105*p**4

    # T_i(X) magnitude for each i.
    val = [x2 + q*x4*x4/2 + x2*x4*x4/6 + x6**3*x4*x4/12,
           q*x2/2 + x4**4/12+.5+x2*x2/2+x4**4/8,
           2*x2/3 + 5*x2*x4*x4/18,
           1/6 + 5*x2*x2/24, x2/12, x2*0+1/72]
    # Nonlocal expectation difference
    dm2p=(2*x+ri)*r+p
    dm3p=3*m*m*r+3*p*m2
    var2=4*p*m2**2+2*p*p
    var3=9*p*m4**4+36*p*p*m2**2+15*p**3
    mean32=dm3p*(m4*m4+p)+x6**3*dm2p+np.sqrt(var2*var3)
    mean22=dm2p*(m4*m4+p+x4*x4)+var2
    dm2=(2*x2+r)*r+p
    dm3=3*m4*m4*r+3*p*m2
    dm4=4*m6**3*r+6*p*m2**2+3*p*p
    dmQ2=q*(2*x+ri)*r+dr*m4*m4+(p+2*c)*m2
    dmQ1=q*r+dr*m2+c
    T1m=r+dmQ2/2+dm3/6+mean32/12
    E=[T1m,dmQ1/2+dm4/12+dm2/2+mean22/8,
       2*r/3+5*dm3/18,5*dm2/24,r/12,0*r]
    # derivative bounds
    QY_Y=np.sqrt(u*u*(m*m+p)+z*v2+4*c*u*m2+2*c*c)
    der32=3*3.34*np.sqrt(v8)+2*3.34*np.sqrt(v8)
    der22=4*3.34*np.sqrt(v6)
    der=[1+41*np.sqrt(v4)+QY_Y+np.sqrt(v4)/2+der32/12,
         np.sqrt(u*u+z)+np.sqrt(v6)/3+np.sqrt(v2)+der22/8,
         2/3+5*np.sqrt(v4)/6, 5/12*np.sqrt(v2), 1/12,0]
    # trapezoid, numerator factors
    p2=r*r+p
    p4=ri**2*r*r+6*p*r*r+3*p*p
    nu3=ri*r*r+3*p*r
    xnu2=x*r*r+x2*p
    if signed is not None:
        val,E,der,nu3,xnu2=signed
    return tuple(np.asarray(x) for x in [val,E,np.broadcast_arrays(*der),nu3,xnu2,t,r,p2,p4,x2])

def delta(X,h=0,k=27,signed=None):
    val,E,der,nu3,xnu2,t,r,p2,p4,x2=moms(X,h,signed=signed)
    b=2.28/2.68*(1-.99732**np.arange(k+1,k+17))
    B=np.r_[1,[(b**i).mean() for i in range(1,7)]]
    d=.00228
    n=np.arange(1,7)[:,None]
    main=.0005*((B[:-1,None]*d*n*val+B[1:,None]*E).sum(0))
    sd=.0005*np.sqrt(.002)*(B[1:,None]*der).sum(0)
    tmp=((2*B[1]+3*d)*nu3+6*d*xnu2+3*d*(2*B[1]+d)*p2+6*d*d*x2*r+(6*d*d*B[1]+d**3)*r+d**3*(2*x2+2*B[1]))/24
    dtmp=np.sqrt(.002)*((6*B[1]+9*d)*np.sqrt(p4)+12*d*x2*np.sqrt(11.1**2*r*r+.246)+6*d*(2*B[1]+d)*np.sqrt(p2)+6*d*d*x2+(6*d*d*B[1]+d**3))/24
    mu=main+tmp
    M=np.hypot(mu,sd+dtmp)
    H=(mu+M*(np.exp(t*t/2)+np.sqrt(np.expm1(t*t))))/2
    W=2.74*ndtr(ndtri(np.minimum(1,H/(1-np.exp(-2.74))))+t)+M
    return np.array([main,tmp,sd,dtmp,mu,M,H,t,W])
def describe(mat,label):
    print(label)
    print(np.round(np.quantile(mat,[0,.5,.95,.99,1],axis=1).T,8))
if __name__=='__main__':
    X=np.load(base/'research051/dev.npy')
    states=g['vals'](X).T
    pp=np.loadtxt(base/'research051/quick.csv',delimiter=',')[:,-1]+1e-8
    q=np.exp(.1375*np.minimum(0,states[0]**2-11.25))
    m,t,_=cover.compute(states,0)
    old=2.94*sum(ndtr(ndtri(m*1.105/y)+t) for y in [1,2.94])
    bound=delta(states)
    describe(np.vstack((8*pp,q,old,q*old/(8*pp))),'162')
    describe(np.vstack((bound,q*bound[-1]/(8*pp))),'approx')
