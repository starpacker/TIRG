"""Floating proposals. No evidential role."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from prices import *
import numpy as np
from scipy.optimize import linprog
@cache
def power(j,d,s):
    return float(cost(j,F(str(d)),F(str(s))))
@cache
def residual(j):
    return float(tail(j,450))
def proposal(K,test=0):
    n={9:6,18:12,45:24}[K]
    w0={9:.110492,18:.053400,45:.014526}[K]
    ratio=float(ratios(K))
    rho=np.r_[np.linspace(0,6,39),np.geomspace(6.2,80,9),1e3]
    ts=np.cos(np.linspace(0,np.pi,22))
    r,t,k,w=(q.ravel() for q in np.meshgrid(rho,ts,[9,81],[0,1]))
    y=r*t
    v=r*r*(1-t*t)/.115
    U=r*r
    z=y+.824
    a=np.minimum(450,k*v)
    @cache
    def gen(j,d,s):
        l=y-s
        P=l*l+d*v
        m=l+3*d*z
        R=(1+122*d-l*z-l*z**3/6+(-d-z*(l+d*z)/2+(m-.06*d*k)**2/(24*d)+(-d+.02*l)*k)*v-d*v*v/6)
        B=R if j==1 else j*P**(j-2)*(P*R+2*(j-1)*(l*l+d*d*v))
        return P**j,B
    def generator(j,d,s,e,alpha):
        # c0=0.08, beta=.08
        P,B=gen(j,d,s)
        M=1+alpha*w
        C0=.08
        C=1-.03058*np.sqrt(a)-.0004*a/(1-C0)
        if test==0:C=1-.03058*np.sqrt(450)-.0004*450/(1-C0)
        if test==2:
            C0=0.
            C=.16
        b=.08 if alpha else 0
        K1=1-C0+alpha*(1+K)+K*(C-b)
        if alpha:
            K1-=.0004*alpha**2*n*a/b+alpha**2*(z*z+n*v)/4
        return (B+e*P)*M-(C0+w*K1)*P
    def fee(j,d,s,e,alpha):
        f=(1+alpha*ratio)*power(j,d,s)/4
        w=j*j*(.15+d/2)*(1+alpha)*power(j-1,d,s)/e
        return f+w+.07*residual(j)*max(1,d/.115)**j*(1+abs(s)/14)**(2*j)
    grid=[(3,d,s,e,a) for d in [.09,.105,.115,.125,.135,.15,.17]
          for s in [-.5,-.2,0,.2,.5] for e in [.4,.8,1.6,3.2] for a in [0,.3,.7]]
    M=np.vstack([-np.ones_like(y),-w]+[generator(*j) for j in grid]).T
    scales=(1+U)**4
    M=M/scales[:,None]
    c=np.array([1.188407,n*w0]+[fee(*j) for j in grid])
    for p in (3,4):
        rhs=-w*U**p/scales-1e-6
        norm=np.maximum(abs(M).max(axis=0),c/1e5)
        sol=linprog(c/norm,A_ub=M/norm,b_ub=rhs,options={'primal_feasibility_tolerance':1e-9})
        assert sol.success,sol
        x=sol.x/norm
        print(K,p,test,c@x/n,x[:2],[(t,round(v,7)) for t,v in zip(grid,x[2:]) if v],flush=True)
if __name__=='__main__':
    for K in (9,18,45):
        for p in [1,0]:proposal(K,p)
