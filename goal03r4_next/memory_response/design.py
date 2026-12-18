"""Floating design of positive multipliers only. Certified separately on all spectra."""
import os,sys
from pathlib import Path
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.optimize import minimize
D=.55
K=.25*np.exp(D)*(1+np.cosh(.3))
def design(kind):
    r=np.array([.697628544,3.141107333])
    i=np.arange(1.,48)
    t=np.unique(np.r_[np.linspace(0,.99,64),np.linspace(.99,1,13)])[:,None]
    M=np.cosh(D/32)-1;N=np.sinh(D/32)
    H=np.array([[M,N],[N,M]])
    T=(1-t**8)/2
    basis=np.polynomial.chebyshev.chebvander(2*i/48-1,4)
    def data(z):
        v=np.exp([z[0],0]);v/=v@r/r.sum()
        w=np.exp(basis@z[2:-1].reshape(5,2))*i[:,None]/v
        R=np.exp(z[1])
        if kind=='odd':c,d=0,1
        elif kind=='joint':c,d=.5,K
        elif kind=='mixed':c,d=1,1
        elif kind=='passive':c,d=0,1
        else:raise ValueError
        lam=1/(d*(1+1/R))
        A=c/(1-lam*c)*(1-T)+d/(1-lam*d)*T
        E=np.hstack((A/(1+lam*A),0*T))
        if kind!='passive':E+=np.array([np.cosh(D/2)-1,np.sinh(D/2)])/lam
        return v,w,lam,E
    def cons(z):
        v,w,lam,E=data(z)
        p=np.broadcast_to(1/v,E.shape)
        minslack=1
        for y in w:
            gap=1-p*(H@(1/y))
            minslack=min(minslack,gap.min())
            p=t*p/np.maximum(.01,gap)+1/v+(1-t)*y
        return np.r_[minslack-.01,((z[-1]-p*E)/50).flatten()]
    x0=np.zeros(13);x0[2]=x0[3]=.6;x0[-1]=130
    res=minimize(lambda z:z[-1]/50,x0,method='SLSQP',bounds=([(-4,4),(-6,5)]+[(-3,3)]*10+[(0,1.e3)]),
                 constraints={'type':'ineq','fun':cons},options=dict(ftol=1e-7,maxiter=85))
    v,w,lam,E=data(res.x)
    out=[*(np.round(v*1e6).astype(int)),int(round(lam*1e6))]
    print(kind,res.success,res.fun*50,res.nit,np.sqrt(res.fun*50*r.sum()*1e-6),out,flush=True)
    return np.r_[out,np.round(w.flatten()*1e5).astype(int)]
if __name__=='__main__':
    a=[design(k) for k in ('passive','odd','mixed','joint')]
    np.savetxt(Path(__file__).with_name('prices.design.tsv'),np.column_stack(a),fmt='%d',delimiter='\t')
