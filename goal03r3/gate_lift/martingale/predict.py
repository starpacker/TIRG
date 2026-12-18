"""Deterministic sensitivity forecast for a martingale variational sign."""
import numpy as np
def estimate(g=.58,x0=.019,y0=.0036,eps=.025):
    a=2.28/2.68*(1-.99732**np.arange(27,43))
    x=np.linspace(0,1,20001)
    z=x*x
    d=2*g-.5*np.maximum(0,1+x-2*g)
    f=z+(1+eps)*np.maximum(0,z+x-g)**2/(4*d)
    ratio=np.divide(f,z,out=np.ones_like(z),where=z>0)*(1-.4*z)
    lam=max(ratio)
    LD=max(2*(1-z)**2*(1+1.2*z)/(1-.4*z)**3)
    m=.000445;s=.000198;W=m*m+s*s
    V=np.array([x0,y0,1.])
    X,Y,o=np.eye(3)
    H=0
    for k in range(16):
        q=np.sqrt(Y@V-(X@V)**2)
        L=(X@V)/q
        Q=(m-s*L)*X+s*Y/(2*q)+s*(1+L*L)*q/2*o
        H=H+lam*Q+W*o
        Y=Y+12*(Q+LD/2*W*o)
        X=X+LD*m*o
    B=3.37*a**4/16000
    C=2*np.sqrt(np.sqrt(W)*4.26/16000)*sum(a**2)
    H+=C/2*(X/np.sqrt(X@V)+o*np.sqrt(X@V))
    U=.53*(np.sqrt(2*np.sqrt(W))+.00115)**4+2*B
    fee=0
    for dd,L in [(3*g-1,2-2*g),(2*g,1-g)]:
        drift=(4/3*np.sqrt(W)+L*np.sqrt(U))**2
        if dd==3*g-1:drift+=4*(2-g)*W+L**2*2*B/eps
        fee+=drift.sum()/(8*dd)
    trigger=16*(g*min(y*1e-6 for c,y in [(.22,31.940884),(.24,33.777455),(.26,35.614196),(.28,37.45107)] if g*c>.15055)+.000001276973)
    H+=o*(B.sum()+fee+trigger)
    return np.r_[H[:2],H[-1],lam,LD,fee,trigger]
if __name__=='__main__':
    for g in [.538,.563,.58,.60,.628,.64,.66,.685,.692]:
        print(g,estimate(g=g))
