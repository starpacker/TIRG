"""Diagnostic reach of dense time multipliers for the B same-field functional."""
from pathlib import Path
import sys
import fit,same
import numpy as np
here=Path(__file__).resolve().parent
def setup(D,U,V):
    a=tuple(float(v.b) for v in same.capped(D,U,V))
    d=float(D)/32
    x,z,r,k,m,w,cost=same.optimize(float(D),*a)
    fit.k0=k
    fit.m0=m
    fit.omega=w.T
    fit.c=np.cosh(d)-1
    fit.s=np.sinh(d)
    f,P=same.objective()
    fit.R=np.array(a)**2
    fit.V=f**2
    fit.G=(P.T@P)[None]/m[:,None,None]
    # A positive comparison metric allowing for the target nullspace.
    A=fit.c*w+fit.s*w[:,::-1]
    fit.Q=np.linalg.inv(np.linalg.cholesky(fit.G+np.array([np.diag(np.r_[row,0]) for row in A.T])))
    fit.U0=fit.Q@fit.G@fit.Q.transpose(0,2,1)
    return a,cost
def run(D,e,o):
    a,cost=setup(D,e,o)
    print('diagonal',D,e,o,a,cost)
    x=fit.origin()
    k,W,nu,L=fit.matview(x)
    fit.peak(k,W,nu,301)
    lam=np.r_[-1.,-.95,-.6,0.,.6,.84,.90,.93,.95,.96,.97,.98,.985,.99,.995,.997,.998,.999,1.]
    for eps,n in [(.00005,90),(.00001,120),(.000003,150)]:
        x=fit.step(x,lam,eps,n,punish=400)
        k,W,nu,L=fit.matview(x)
        z=fit.peak(k,W,nu,401)
        more=[l[f<.0002] for l,f in z]
        lam=np.unique(np.concatenate([lam,*more]))
        print('apparent gain',1-fit.loss(k,fit.m0/nu),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
