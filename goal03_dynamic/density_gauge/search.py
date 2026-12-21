"""Numerical search. Failure or success has no effect on the rational certificate."""
import numpy as np
from scipy.optimize import minimize
from propose import trial,sys,json
def pars(p):
    k,lam,u,z,corr,L=p
    return dict(kappa=round(k,8),lam=round(lam,8),b=1+round(u,8),L=round(L,8),center=round(z,8),corr=round(corr,8))
def price(p):
    try:
        value=trial(n=54,iter_max=13,verbose=False,**pars(p))[1]
        print(value,p,flush=True,file=sys.stderr)
        return value
    except (AssertionError,TypeError):return 1.e5
if __name__=='__main__':
    opt=minimize(price,[4,1.32,.6,1.54,-.085,2.67],method='Nelder-Mead',bounds=[(.01,9),(.9,1.9),(.2,2),(-3,4),(-.65,.6),(1.1,8)],
                 options=dict(maxiter=75,xatol=1.e-4,fatol=.0001))
    print(json.dumps(pars(opt.x)))
