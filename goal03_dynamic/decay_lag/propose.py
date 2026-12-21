"""Floating candidate search. No certificates or physical trajectories."""
from math import comb
import numpy as np
from scipy.optimize import minimize
from pathlib import Path
import json,sys

delta=.115
def base(n,j,x):return (1-x)**(n-j)*x**j if 0<=j<=n else x*0.
def terms(n,x):
    h=np.array([base(n,j,x) for j in range(n+1)])
    u=np.array([(n-j)*base(n-1,j,x) for j in range(n+1)])
    w=np.array([j*base(n-1,j-1,x) for j in range(n+1)])
    a=np.arange(n+1)[:,None]
    c=2*(2*(n-a)-1)*u+delta*(244+4*(a-1))*w
    return h,u,w,c
def run(n,b,prev):
    xx=np.linspace(0,1,101)
    yy=np.r_[np.linspace(-3,3,45),np.geomspace(3.1,2000,27),-np.geomspace(3.1,2000,27)]
    x,y0,k=np.meshgrid(xx,yy,[9,81])
    x,y0,k=map(np.ravel,[x,y0,k])
    y=y0*np.sqrt(1-x)
    v=x*y0*y0/delta
    z=y+.824
    h,u,w,c=terms(n,x)
    l=c+j0(b,n,h,y0)+u*(2*y*(-z-z**3/6-z*v/2+.02*k*v))+w*2*delta*v*(-1-k-z**2/2-v/6)
    p=terms(n-1,x)[0]
    target=(n*np.array(prev)@p)
    scale=1+0.1*y0**4
    # Fix c0=1 and use the final slot to pay the cost A.
    h=terms(n,xx)[0]
    wh=np.outer(np.ones(n+1),np.minimum(xx,1))
    ch=(h[:,1:]/wh[:,1:]).T
    high=(1-h[0,1:])/xx[1:]
    def fn(xc,ix=slice(None)):
        q=np.r_[1.,xc[:-1]]
        A,B=q@u[:,ix],q@w[:,ix]
        D=2*y[ix]*A/(delta*B)+(6*z[ix]-.12*k[ix])
        cost=(xc[-1]*target[ix]-q@l[:,ix]-v[ix]*delta*B*D**2/48)/scale[ix]
        du=D*y[ix]*v[ix]/12
        dw=(D**2-2*D*(2*y[ix]*A/(delta*B)))*delta*v[ix]/48
        Jac=np.vstack([-l[1:,ix]-u[1:,ix]*du-w[1:,ix]*dw,target[ix]])/scale[ix]
        return cost,Jac.T
    x0=np.r_[[comb(n,i) for i in range(1,n+1)],50.]
    subset=np.arange(0,len(x),20)
    for _ in range(18):
        def fun(q):return np.r_[fn(q,subset)[0],high-ch[:,1:]@q[:-1]]
        def jac(q):return np.vstack([fn(q,subset)[1],np.column_stack([-ch[:,1:],np.zeros(len(high))])])
        z0=minimize(lambda q:q[-1],x0,method='SLSQP',bounds=[(.005,3.*comb(n,i)) for i in range(1,n+1)]+[(1.,150.)],
                    constraints={'type':'ineq','fun':fun,'jac':jac},options=dict(maxiter=70,ftol=1e-8))
        x0=z0.x
        arg=fn(x0)[0]
        if min(arg)>-1e-6:break
        subset=np.unique(np.r_[subset,np.argsort(arg)[:40]])
    return np.r_[1.,x0[:-1]],x0[-1],min(arg)
def j0(b,n,h,y0):return n*b*h*y0**2
if __name__=='__main__':
    for n in (3,4):
        for b in ([2,2.5,3] if n==3 else [2,2.5,3,3.25,3.5]):
            candidate,a,e=run(n,b,[comb(n-1,i) for i in range(n)])
            print(b,n,candidate,a,e,flush=True)
