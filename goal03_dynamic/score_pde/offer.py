"""Choose exact certificate parameters. Numerical proposals only."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from prices import *
import numpy as np
from scipy.optimize import linprog

@cache
def terms(j,d,e):
    d,e=F(str(d)),F(str(e))
    return float(cost(j,d,0)/4+j*j*(F('.15')+d/2)/e*cost(j-1,d,0)
          +F('.065')*max(1,d/delta)**j*tail(j,475))

def solve(K):
    n=h.sized[K]
    w0={9:.110492,18:.053400,45:.014526}[K]
    x=np.r_[-1e5,np.linspace(-15,-6,13),np.linspace(-5.99,5.99,85),np.arange(6,16),1e5]
    a=np.unique(np.r_[np.arange(0,23)**2,475,700,1200,1e4,1e10])
    r=np.linspace(0,1,8)
    y,A,t=(i.ravel() for i in np.meshgrid(x,a,r))
    v=A*(t/9+(1-t)/81)
    U=y*y+.115*v
    z=y+.824
    A0=np.minimum(A,475)
    @cache
    def gen(d):
        m=y+3*d*z
        H=y*y+d*v
        R=1+122*d-y*z-y*z**3/6+(-d-z*(y+d*z)/2)*v+(-d+.02*y)*A-d*v*v/6
        R+=(m*m*v-.12*m*d*A+.0036*d*d*(90*A-729*v))/(24*d)
        return H,R
    def generator(j,d,e,C0):
        H,R=gen(d)
        B=j*H**(j-2)*(H*R+2*(j-1)*(y*y+d*d*v))
        C=1-.03058*np.sqrt(A0)-.0004*A0/(1-C0)
        assert C.min()>0
        return (B+(e-C0)*H**j,B+(e-1-K*C)*H**j)
    opts=[(j,d,e,C0) for j in (3,4) for d in [.11,.12,.13,.14,.15,.16,.18]
          for e in [.4,.7,1.2,2.] for C0 in [0,.32]]
    c=np.array([1.188407,n*w0]+[terms(j,d,e) for j,d,e,C0 in opts])
    m=np.vstack([(np.ones_like(U)*(-1),np.ones_like(U)*(-1)),(np.zeros_like(U),-np.ones_like(U))]+
                [generator(*row) for row in opts]).reshape(len(opts)+2,-1).T
    def best(p):
        scales=(1+np.tile(U,2))**5
        W=m/scales[:,None]
        b=np.r_[np.zeros_like(U),-U**p]/scales
        norm=np.maximum(abs(W).max(axis=0),c/1e5)
        sol=linprog(c/norm,A_ub=W/norm,b_ub=b-1e-9,options={'primal_feasibility_tolerance':1e-10})
        assert sol.success,sol
        x=sol.x/norm
        print(K,p,c@x/n,x[:2],[(t,float(round(v,8))) for t,v in zip(opts,x[2:]) if v],flush=True)
        return dict(A=float(x[0]),B=float(x[1]),weights=[(*t,float(v)) for t,v in zip(opts,x[2:]) if v])
    return {p:best(p) for p in range(1,5)}
if __name__=='__main__':
    s={K:solve(K) for K in (9,18,45)}
    (here/'proposed.json').write_text(json.dumps(s,indent=2)+'\n',encoding='UTF-8')
