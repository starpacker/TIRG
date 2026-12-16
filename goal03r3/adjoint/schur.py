"""Parity-preserving one-step transfer. Formula and conventions in schur.md."""
from fractions import Fraction as F
from pathlib import Path
from mpmath import iv
import numpy as np
import sys
here=Path(__file__).resolve().parent
R=iv.mpf
def exact(x):
    if isinstance(x,(float,np.floating)):return F.from_float(float(x))
    return F(x)
def asiv(x):
    x=exact(x)
    return R(x.numerator)/x.denominator
def beta0():
    sys.path.insert(0,str(here.parent/'duality'))
    import budget
    return budget.controls()[0]
def inputs(RMS,rr,D,beta):
    if beta is None:beta=beta0()
    b=np.asarray(beta,dtype=object)
    assert b.shape==(2,64)
    assert len(RMS)==len(rr)==2 and exact(D)>0
    assert all(exact(x)>=0 for x in (*RMS,*rr))
    assert all(exact(x)>0 for x in b[:,:63].ravel()) and all(exact(x)>=0 for x in b[:,63])
    return b[:,62::-1].T.copy()
def optimize(RMS,rr,D,beta,iterations=400):
    # Positive candidates only. Every iterate admits an independent upper bound.
    B=inputs(RMS,rr,D,beta).astype(float)
    A=np.maximum(np.array(RMS,float),1.e-30)
    r=np.maximum(np.array(rr,float),1.e-30)
    k=float(D)/32
    c,s=np.cosh(k),np.sinh(k)
    H=np.array([[c,s],[s,c]])
    g=np.sqrt(64./63)*np.tile(A,(63,1))
    for j in range(iterations):
        z=np.empty_like(g)
        h=np.zeros_like(g)
        z[0]=g[0]
        for i in range(1,63):
            h[i]=np.sqrt(H@(z[i-1]**2))
            z[i]=g[i]+h[i]
        profile=np.sqrt(np.sum(z*z/B,axis=0))
        tau=r/(B*profile)
        grad=tau*z
        for i in reversed(range(1,63)):
            grad[i-1]+=z[i-1]*(H@(grad[i]/h[i]))
        nxt=grad*(8*A/np.linalg.norm(grad,axis=0))
        if np.max(abs(g[1:]-nxt[1:])/g[1:])<1.e-11 and np.max(abs(g[0]-nxt[0])/A)<1.e-11:break
        if j+1<iterations:g=nxt
    rho=np.zeros_like(g)
    rho[1:]=h[1:]/g[1:]
    return rho,tau,float(r@profile)
def verify(RMS,rr,D,beta,rho,tau):
    # Treat binary64 candidate coefficients as exact rational numbers.
    old=iv.dps
    iv.dps=48
    try:
        B=inputs(RMS,rr,D,beta)
        assert np.shape(rho)==np.shape(tau)==(63,2)
        assert np.all(np.asarray(tau)>0) and np.all(np.asarray(rho)[1:]>0)
        k=asiv(D)/32
        c=(iv.exp(k)+iv.exp(-k))/2
        s=(iv.exp(k)-iv.exp(-k))/2
        assert c>0 and s>0
        adj=[[R(0),R(0)] for _ in range(63)]
        obs=[[R(0),R(0)] for _ in range(63)]
        cur=[R(0),R(0)]
        for i in reversed(range(63)):
            new=[]
            for q in range(2):
                w=asiv(tau[i,q])
                p=cur[q]+w/2
                obs[i][q]=1/(2*w*asiv(B[i,q]))
                v=asiv(rho[i,q]) if i else R(0)
                adj[i][q]=64*p*(1+v)
                if i:new.append(p*(1+1/v))
            if i:
                cur=[c*new[0]+s*new[1],s*new[0]+c*new[1]]
        coeff=[max(y[q].b for y in x) for x in (adj,obs) for q in range(2)]
        bound=sum(b*asiv(r)**2 for b,r in zip(coeff,(*RMS,*rr)))
        return bound,coeff
    finally:iv.dps=old
def certificate(RMS,rr,D='.8',beta=None,verbose=False):
    rho,tau,target=optimize(RMS,rr,D,beta)
    bound,coeff=verify(RMS,rr,D,beta,rho,tau)
    if verbose:
        print('D, R, r',D,RMS,rr)
        print('proposal, outward upper',target,bound)
        print('Schur coefficients R_e,R_o,r_e,r_o',*(np.nextafter(float(v.b),np.inf) for v in coeff))
    return bound
def upper(RMS,rr,D='.8',beta=None):
    return float(np.nextafter(float(certificate(RMS,rr,D,beta).b),np.inf))
if __name__=='__main__':
    sys.path.insert(0,str(here.parent/'duality'))
    import budget
    w,yp=budget.controls()
    a=np.ones(64)/64
    for D in ('.8','.9'):
        f,g=budget.rates(float(D))
        m=np.array([[budget.norm(mat,a,p) for p,mat in zip(w,pair)] for pair in ((f,g),(g,f))])
        R0=('.0002','.0008')
        for obs in (('4e-6','2e-6'),('5e-6','2.5e-6'),('6e-6','4e-6'),('8e-6','5e-6')):
            print('separate SVD, illustrative',np.array(R0,float)@m@np.array(obs,float))
            certificate(R0,obs,D,w,True)
