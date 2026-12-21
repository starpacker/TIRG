"""Optional floating search. No fitted weights are trusted in charge.py."""
import numpy as np
from scipy.optimize import linprog as lp
from scipy.integrate import cumulative_trapezoid as cum
from scipy.special import ndtr
m=1.054841076764
def J(r):
    x=np.linspace(.0,.995,10000)
    y=np.arctanh(x)
    f=2*x*y
    j=x*y+.5*np.log1p(-x*x)
    h=np.maximum(x-r,0)/(1-r)
    p=cum(cum(4*h/(1-x*x)**2,x=x,initial=0),x=x,initial=0)
    return ((f-p)/(4*j+1e-30)).max()

def val(r,v):
    a=np.arctanh(r)
    u=v/125
    x=(u-a)/np.sqrt(u)
    h=ndtr(x);t=(1+r)/(1-r)*ndtr((-u-a)/np.sqrt(u))
    S=h+t;K=h-t
    H=125*(K+a*S-2*np.sqrt(u)*np.exp(-x*x/2)/(2*np.pi)**.5)
    return K,H
def solve(r,lam0=None):
    t=np.array([.015918660719**2,1.0265894,.00046601089,1])
    grid=np.geomspace(.3,3600,24000)
    S,H=val(r,grid)
    S=np.r_[S,1];H=np.r_[H,125*(1+np.arctanh(r))]
    P=[[1.0001,0,0,0],[0,0,0,1]]
    rhs=[1.0001,0.]
    z=np.array([1.5,.0001,.25,.0])
    for i in range(130):
        l,e,k,c=z
        v=S*l/(l-S)
        lo=np.ones_like(v)*.0001;hi=np.ones_like(v)*100
        for j in range(25):
            eta=np.sqrt(lo*hi)
            w=np.sqrt(v*(1+eta)/(3*e))
            p=np.sqrt(v*(1+1/eta)/(2*k))
            f=p/np.sqrt(w+m)
            lo=np.where(f>=eta,eta,lo)
            hi=np.where(f<eta,eta,hi)
        q=(np.sqrt(w+m)+p)*S/(l-S)
        val0=S*(np.sqrt(w+m)+p+q)**2-H
        diff=val0-(l*q*q+e*w**3+k*p**4+c)
        if diff.max()<1e-8:break
        for a in (diff.argmax(),(diff/(1e-10+np.abs(val0))).argmax()):
            P.append([q[a]**2,w[a]**3,p[a]**4,1])
            rhs.append(val0[a])
        ans=lp(t,-np.array(P),-np.array(rhs),bounds=[(1.2,5),(.00001,1),(.01,10),(0,.1)],options={'primal_feasibility_tolerance':1e-10, 'dual_feasibility_tolerance':1e-10})
        if not ans.success:raise ValueError(ans.message)
        z=ans.x
    print('r',r,'J',J(r),'cost',t@z, 'z',z,'res',diff.max(),'j',i)
    return z
if __name__=='__main__':
    for r in (.33,.40):solve(r)
