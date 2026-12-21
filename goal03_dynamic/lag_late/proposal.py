"""Optional dual proposals only. Analytic Gaussian quadrature, no random samples."""
import os
for s in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[s]='1'
import sys,json
import numpy as np
from pathlib import Path
from fractions import Fraction as F
from scipy.special import gammainc
from scipy.optimize import minimize

base=Path(__file__).resolve().parent.parent
def terms():
    out=[]
    for name,e in [('force_cv/costs',.1),('channel/rates',1.)]:
        d=json.loads((base/(name+'.json')).read_bytes())
        for k,v in d['bounds'].items():
            out.append((k,e,float(F(v['cost']))))
    for k,v in json.loads((base/'ten/radii.json').read_bytes())['W'].items():
        out.append((k,0,v**int(k)))
    return out
def axes(d,prec,n,h):
    x=np.arange(n+1)*h
    p=gammainc(d/2,(x+h/2)**2*prec/2)
    w=np.diff(p,prepend=0)
    use=w>1e-16
    return x[use],w[use]

def inputs():
    g,w=axes(1,2.974,35,.1375)
    z,u=axes(6,11.974,20,.14)
    R,T=np.meshgrid(np.geomspace(.01,11,86),np.arange(21)/20)
    R,T=R.ravel(),T.ravel()
    X=g[:,None]+R*np.sqrt(1-T**2)
    Y=(z[:,None]+R*T)/np.sqrt(6)
    B=np.stack([R**float(F(k))*((e+9*T**2) if e else 1.)/scale for k,e,scale in terms()])
    return X,Y,B,np.outer(w,u).ravel()

def fit(inp,p,l,c=0.,delta=0.):
    X,Y,B,w=inp
    q=p/(p-1)
    A=6*q
    b=l*q/p
    if delta:
        V=(X[:,None,:]**A)*(Y[None,:,:]**q)/(X[:,None,:]**2+c+6*delta*Y[None,:,:]**2)**b
    else:
        U=(X**A/(X*X+c)**b if c else X**(A-2*b))
        V=U[:,None,:]*Y[None,:,:]**q
    V=V.reshape(len(w),-1)
    def f(x):
        z=V-x@B
        j=z.argmax(axis=1)
        return x.sum()+float(w@z[np.arange(len(w)),j]),1-B[:,j]@w
    val=1
    while f(np.full(len(B),val))[0]>100*len(B)*val:val*=10
    v=minimize(f,np.full(len(B),val),method='L-BFGS-B',jac=True,bounds=[(0,None)]*len(B),
               options=dict(maxiter=90,maxls=35,ftol=1e-7))
    print('target',p,l,c,delta,'value',round(v.fun,6),'norm',round(v.fun**(1/q),6),'eval',v.nfev,flush=True)
    print([(k,e,'%.6g'%(x/scale),'%.4g'%x) for (k,e,scale),x in zip(terms(),v.x) if x>v.fun*1e-7],flush=True)
if __name__=='__main__':
    inp=inputs()
    for p,l in [(2,3),(1.5,3),(2,2),(5/3,2.5),(2,1)]:
        fit(inp,p,l)
