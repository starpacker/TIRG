"""Proposals only, no certification here."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'six_defect'))
from static_mom import *
from weighted import tail
tail=lru_cache(None)(tail)
import numpy as np
from scipy.optimize import linprog
@lru_cache(None)
def raw(g,v):
    return sum(comb(g,a)*comb(2*v,b)*comb(2,h)*price(g-a,2*v-b,2-h,a,b,h)
               for a,b,h in product(range(g+1),range(2*v+1),range(3)))
@lru_cache(None)
def cost(j,d,s):
    return sum(comb(j,b)*d**b*comb(2*(j-b),g)*abs(s)**(2*(j-b)-g)*float(raw(g,b))
               for b in range(j+1) for g in range(2*(j-b)+1))
def solve(K,p=3):
    h=435
    c=.188
    n={9:6,18:12,45:24}[K]
    w0={9:.110492,18:.053400,45:.014526}[K]
    terms=[(j,d,s,e) for j in [1,2,3] for d in [.10,.115,.125,.13,.135,.14,.15]
           for s in [0] for e in [.3,.5,.7,1.,1.3]]
    t=np.cos(np.linspace(0,np.pi,33))
    rho=np.r_[np.linspace(0,5,55),np.geomspace(5.1,100,12),1e4]
    r,t,k,w=(q.ravel() for q in np.meshgrid(rho,t,[9,81],[0,1]))
    y=r*t
    v=r*r*(1-t*t)/.115
    U=r**2
    z=y+.824
    def generator(j,d,s,e):
        a=y-s
        P=a*a+d*v
        m=a+3*d*z
        H=2*(1+122*d-a*z-a*z**3/6+
             (-d-z*(a+d*z)/2+(m-.06*d*k)**2/(24*d)+(-d+.02*a)*k)*v-d*v*v/6)
        R=H if j==1 else j*P**(j-2)*(P*H+4*(j-1)*(a*a+d*d*v))
        return R/2+(e-w*(1+K*c))*P**j
    M=np.vstack([-np.ones_like(y),-w]+[generator(*j) for j in terms]).T
    scale=(1+U)**4
    M=M/scale[:,None]
    rhs=-w*U**p/scale-1e-6
    c=np.array([1.188407,n*w0]+[.25*cost(j,d,s)+j*j*(.15+d/2)/e*cost(j-1,d,s)+
        float(tail(j,h))*.01*max(1,d/.115)**j for j,d,s,e in terms])
    norm=np.maximum(abs(M).max(axis=0),c/1e5)
    sol=linprog(c/norm,A_ub=M/norm,b_ub=rhs,options={'primal_feasibility_tolerance':1e-9})
    assert sol.success,sol
    x=sol.x/norm
    print(K,p,c@x/n,x[:2],[(t,v)for t,v in zip(terms,x[2:])if v])
if __name__=='__main__':
    for K in (9,18,45):
        for p in (1,2,3):solve(K,p)
