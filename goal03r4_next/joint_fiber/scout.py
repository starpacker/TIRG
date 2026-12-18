"""Floating-point separation oracle. No statistical dependence or certificate use."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import differential_evolution,minimize,linprog
from scipy.special import xlogy
lam=1/np.expm1(1.37)
A=1+lam
def phi(x):return (xlogy(1+x,1+x)+xlogy(1-x,1-x))/2
def odds(x):return np.log((1+x)/(1-x))
def geom(r,y,z,tau,detail=False,version=1):
    # normalize M+N=2, r>=0, choose abs sign bias amplitudes y,z.
    # Convex cost in each signed direction odds, not necessarily convex in h.
    v2=1-r*r
    high=1+r
    low=1-r
    disc=(1+lam)**2-(1+2*lam)*r*r
    c=np.cosh(1.74)
    vC=np.sqrt(1+2*lam+lam**2*c*c)-lam*c
    v=np.maximum(np.sqrt(disc)-lam,vC*np.sqrt(v2))
    kappa=(high*phi(y)+low*phi(z))/2
    g=np.minimum(high*np.sqrt(1-y*y),low*np.sqrt(1-z*z))
    D=1-v
    def gain(s):
        a=(lam*s+v)
        e=np.minimum(np.log1p(v/(lam*s)),np.minimum(1.65,np.maximum(0,np.log((a/A)/(g*np.exp(tau))))))
        return a*(-np.expm1(-e))-e*A*g*np.exp(tau)
    if version:
        D+=(gain(high)+gain(low))/2
    if detail:return v,kappa,g,D
    return D,kappa
def price(x,k,tau=.35,version=1,sign=-1,cap='JS'):
    r,y,z=x
    a=(1+r)*(1+y)
    c=(1+r)*(1-y)
    b=(1-r)*(1+z*sign)
    d=(1-r)*(1-z*sign)
    x0=np.tanh(k/2)
    C=x0*k/phi(x0)
    def f(p,q):
        n=p+q
        t=np.abs(p-q)/n
        s=np.abs(np.log(p/q))
        if cap=='JS':
            return n*np.minimum(t*s,C*phi(t))
        if cap=='linear':
            return n*np.where(s>=k,t*(k+np.sinh(k))+1-np.cosh(k),t*s)
        return n*t*np.minimum(s,k)
    D,K=geom(r,y,z,tau,version=version)
    return np.stack((D,K,(f(a,b)+f(c,d))/4))
def opt(k,tau=.35,ver=1,cap='JS',full=False):
    weight=[.000777575453,.0008916096]
    p=np.tanh(np.arange(.02,3.5,.09))
    p=np.r_[0,p,np.tanh(k/2),np.tanh(k/4),.999999]
    pts=np.array(np.meshgrid(p,p,p)).reshape(3,-1)
    P=np.hstack([price(pts,k,tau,ver,sign,cap) for sign in (-1,1)])
    P=P[:,P[2]>1e-11]
    H=P/P[2]
    row=np.unique(np.argmin(H[0,:,None]*np.linspace(.3,1.6,111)[None,:]+H[1,:,None],axis=0))
    a=H[:,row]
    best=None
    for _ in range(22):
        lp=linprog(weight,-a[:2].T,-a[2],method='highs')
        assert lp.success
        if not full:break
        worst=1-1e-8
        j=None
        for sign in (-1,1):
            def fn(x):
                d,e,c=price(x,k,tau,ver,sign,cap)
                return (d*lp.x[0]+e*lp.x[1])/c if c>1e-10 else 2
            opt=differential_evolution(fn,[(0,1-1e-9)]*3,tol=1e-8,seed=935+_,popsize=8)
            if opt.fun<worst:
                worst=opt.fun
                j=price(opt.x,k,tau,ver,sign,cap)
                best=np.r_[opt.x,sign]
        if j is None:break
        a=np.column_stack((a,j/j[2]))
    print(k,tau,ver,cap,*lp.x,lp.fun,best)
if __name__=='__main__':
    import sys
    if 'full' in sys.argv:
        for k in [3.,4.,5.,6.]:opt(k,full=True)
    else:
        for k in [2.85,3.,3.5,4.,4.5,5.,6.,7.,8.]:
            opt(k,ver=0)
            for c in ['JS','linear']:opt(k,cap=c)
