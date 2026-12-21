"""Search only, approximate floating-point LP. Only verify.py asserts bounds."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.optimize import linprog
import json
from pathlib import Path
from math import comb,ceil
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'six_defect'))
import static_mom as w

def charge(i,j):
    x=w.delta**j*sum(w.price(2*i-a,2*j-b,0,a,b,0)*comb(2*i,a)*comb(2*j,b)
                       for a in range(2*i+1) for b in range(2*j+1))
    return ceil(x*10**10)/1e10

def solve(p):
    basis=[(i,j) for i in range(5) for j in range(p+1-i)]
    price=[charge(i,j) for i,j in basis]
    terms=[(j,d,s) for j in range(p-2,p) for d in (.08,.1,.115,.13,.145,.16,.2,.25,.4)
           for s in (-1,-.5,0,.5,1)]
    t=np.cos(np.linspace(0,np.pi,65))
    rho=np.r_[np.linspace(0,5,81),np.geomspace(5.1,100,21),1e4]
    r,t,k=(q.ravel() for q in np.meshgrid(rho,t,[9,81]))
    y=r*t
    v=r*r*(1-t*t)/.115
    U=r**2
    z=y+.824
    def generator(j,d,s):
        a=y-s
        P=a*a+d*v
        m=a+3*d*z
        H=2*(1+122*d-a*z-a*z**3/6+
             (-d-z*(a+d*z)/2+(m-.06*d*k)**2/(24*d)+(-d+.02*a)*k)*v-d*v*v/6)
        if j==1:return H
        return j*P**(j-2)*(P*H+4*(j-1)*(a*a+d*d*v))
    M=np.vstack([-y**(2*i)*(.115*v)**j for i,j in basis]+[generator(*j) for j in terms]).T
    scale=(1+U)**p
    M=M/scale[:,None]
    b=-U**p/scale-.005
    c=np.array(price+[0]*len(terms))
    norm=np.maximum(abs(M).max(axis=0),c/1e4)
    sol=linprog(c/norm,A_ub=M/norm,b_ub=b,options={'primal_feasibility_tolerance':1e-9})
    assert sol.success,sol
    vec=sol.x/norm*1.01
    vec[0]+=2 if p==6 else 100
    saved=[[j,d,s,float(f'{w:.9g}')] for (j,d,s),w in zip(terms,vec[len(price):]) if w>1e-12]
    return dict(costs=[[i,j,float(f'{a:.9g}'),z] for (i,j),a,z in zip(basis,vec,price) if a>0],
                terms=saved,objective=c@vec)

if __name__=='__main__':
    path=Path(__file__).resolve().parent
    res={p:solve(p) for p in (6,7)}
    print(json.dumps(res))
    (path/'prices.json').write_text(json.dumps(res,indent=1)+'\n',encoding='utf8')
