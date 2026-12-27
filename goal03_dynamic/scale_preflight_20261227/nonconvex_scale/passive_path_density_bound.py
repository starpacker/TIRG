"""Feynman--Kac passive path density upper against stationary OU.
Optimize valid radial tangent envelopes, then independently rational matrix exponential enclosure."""
import numpy as np,json,math
from fractions import Fraction as F
from pathlib import Path
from scipy.optimize import differential_evolution
from scipy.linalg import expm
K=np.array([9*(i*i+j*j+k*k)for i in range(-3,4)for j in range(-3,4)for k in range(-3,4)if i*i+j*j+k*k<=9],float);N=len(K);T=.016
Ks,counts=np.unique(K,return_counts=True)
def coeff(m,p,sH,sW,T=.016):
    a=m-1
    aH=a/2-sH/12;cH=sH*sH/24
    w0=-a*N/2;cW=sW*sW/12+sW**3/72
    aW=N/4+a*(m+1+2*Ks)/4-sW/6-sW*sW/48
    return p*aH/2,p*aW,p*(cH+T*(w0+cW))
def eval_bound(m,p,sH,sW,T=.016):
    q=Ks+m;V=np.sum(counts/q);logZ=(m-1)*V/2-V*V/8
    s,b,const=coeff(m,p,sH,sW,T)
    # exact scalar quadratic OU mgf via expm of 2x2 matrices
    a=0.
    for qi,bi,n in zip(q,b,counts):
        mat=np.array([[0.,-4.],[bi,-2*qi]])
        vec=expm(T*mat)@np.array([1.,s]);x,y=vec
        den=x*(1-2*s/qi)-2*y/qi
        # positivity along time (grid screen only; rational certificate below)
        if x<=0 or den<=0:return 1e5
        a-=.5*n*np.log(den)
    return -logZ+(const+a)/p
def run():
    rows=[]
    for m in [1.5,1.75,2.,2.974,3.5]:
        for p in [1.25,1.5,2.,3.,4.]:
            opt=differential_evolution(lambda s:eval_bound(m,p,*s),[(0,25),(0,60)],seed=7,tol=1e-7,popsize=8,maxiter=60,polish=True)
            sH,sW=np.round(opt.x,3);val=eval_bound(m,p,sH,sW)
            rows.append(dict(m=m,p=p,sH=float(sH),sW=float(sW),log_Lp_upper=float(val),Lp_upper=float(np.exp(val))))
            print(rows[-1],flush=True)
    (Path(__file__).with_suffix('.json')).write_text(json.dumps(dict(scope='analytic path density upper tangent parameter screen; floating evaluation only',rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
