"""Nonlinear simultaneous camera-null path transport on true Fourier MH.
Deterministic test states only, no acquired trajectories.
"""
import numpy as np
from collections import Counter
from fractions import Fraction as F
from mh_local_affine_check import wave,K,h,g,idx,model,state,field,restrict
from mh_bridge_shape_descriptor import ebasis
W=[tuple(k)for k in wave];KW={k:int(K[i])for i,k in enumerate(W)}
zero=idx[(0,0,0)]
Jcap=500.
def project(x):
    if np.sum(K*abs(x)**2)<=Jcap:return x
    lo=0.;hi=1.
    def value(t):return np.sum(K*abs(x/(1+t*K))**2)
    while value(hi)>Jcap:hi*=2
    for _ in range(70):
        mid=(lo+hi)/2
        if value(mid)>Jcap:lo=mid
        else:hi=mid
    return x/(1+hi*K)
def f(x):
    # Only the active force, no change to full physical kernel.
    grad=[field(3j*wave[:,j]*x)for j in range(3)]
    return g*restrict(sum(a*a for a in grad))
def cameras(label):
    C=[(1,0,0),(-1,-1,0),(1,2,0)if label=='A'else(2,1,0)]
    V=set(C+[tuple(-a for a in k)for k in C])
    return np.array([k not in V for k in W])
def basis(mask):
    E=np.array([np.eye(1,len(W),zero,dtype=complex).ravel()]+[e for k,m in zip(W,mask)if m and k>tuple(-i for i in k)for e in ebasis(k)])
    assert E.shape==(117,123) and np.max(abs(E.conj()@E.T-np.eye(117)))<1e-12
    return E
def deriv_cap_cert(mask):
    # Full input (not just H) important because Euclidean cap may affect V.
    cnt=Counter()
    for k in [k for k,m in zip(W,mask)if m]:
      for i in W:
       m=tuple(a-b for a,b in zip(k,i))
       if m in KW:cnt[m]+=(F(1,50)*(KW[i]+KW[m]-KW[k]))**2
    return max(v/KW[m]for m,v in cnt.items()if KW[m])
def compact(X):
    Z=[X[0]];which=[0]
    for x in X[1:]:
        if not np.array_equal(x,Z[-1]):Z.append(x)
        which.append(len(Z)-1)
    return np.array(Z),np.array(which)
def cent(v):
    c=np.vstack([np.zeros((1,v.shape[1]),complex),np.cumsum(v,axis=0)])
    return c-c[-1]/2
def solve(Z,mask,tol=2e-13):
    # Solve implicit c(z) by proved contraction.
    c=np.zeros_like(Z);m=len(Z)-1
    if m==0:return c
    for n in range(100):
        fp=np.array([mask*f(project(x))for x in Z+c])
        fm=np.array([mask*f(project(x))for x in Z-c])
        c1=cent(h/2*(fp[:-1]+fm[1:]))
        if np.max(np.linalg.norm(c1-c,axis=1))<tol:return c1
        c=c1
    raise RuntimeError('contraction did not converge')
def maps(Z,mask):
    X,which=compact(Z);c=solve(X,mask)
    return (X+c)[which],(X-c)[which],c[which]
def invert(X,mask,sign,tol=3e-12):
    # Invert x=z+sign*c(z), preserving flags and camera.
    X,which=compact(X);Z=X.copy()
    for n in range(100):
        Z1=X-sign*solve(Z,mask)
        if np.max(np.linalg.norm(Z1-Z,axis=1))<tol:return Z1[which]
        Z=Z1
    raise RuntimeError('inverse not converged')
def df_hidden(x,E):
    # Unclipped derivative (used only inside Jcap).
    assert sum(K*abs(x)**2)<Jcap
    G=[field(3j*wave[:,j]*x)for j in range(3)]
    def one(e):
        B=[field(3j*wave[:,j]*e)for j in range(3)]
        return (E.conj()@(2*g*restrict(sum(a*b for a,b in zip(G,B))))).real
    L=np.array([one(e)for e in E]).T
    assert abs(np.trace(L))<2e-11
    return L
def jacratio(P,Q,mask):
    P,w=compact(P);Q,w1=compact(Q);assert np.array_equal(w,w1)
    E=basis(mask)
    assert np.max([sum(K*abs(x)**2)for x in np.r_[P,Q]])<Jcap
    PLUS=np.eye(117);MINUS=np.eye(117)
    for i in range(len(P)-1):
        PLUS=(np.eye(117)+h*df_hidden(P[i],E))@PLUS
        MINUS=MINUS@(np.eye(117)+h*df_hidden(Q[i+1],E))
    return np.linalg.slogdet(np.eye(117)+MINUS)[1]-np.linalg.slogdet(np.eye(117)+PLUS)[1]
if __name__=='__main__':
 for label in ('A','B'):
    mask=cameras(label);assert sum(mask)==117
    coef=deriv_cap_cert(mask);assert coef==F('1.9728');print(label,'hidden count',sum(mask),'exact coefficient',coef)
    for amp in (4.,16.,28.):
        Z=np.array([state(amp*(1+.04*np.sin(i/4)),.3+.06*i)for i in range(17)])
        Z[4]=Z[3];Z[11]=Z[10]
        P,Q,c=maps(Z,mask)
        assert np.array_equal(P[:,~mask],Z[:,~mask]) and np.array_equal(Q[:,~mask],Z[:,~mask])
        assert np.max(abs(invert(P,mask,1)-Z))<2e-11
        assert np.max(abs(invert(Q,mask,-1)-Z))<2e-11
        Rp,Rm,_=maps(Z[::-1],mask)
        assert np.max(abs(Rp-Q[::-1]))<2e-11 and np.max(abs(Rm-P[::-1]))<2e-11
        worst=0.
        for i in range(len(Z)-1):
            if np.array_equal(Z[i],Z[i+1]):
                assert np.array_equal(P[i],P[i+1]) and np.array_equal(Q[i],Q[i+1]);continue
            fp=mask*f(P[i]);fm=mask*f(Q[i+1])
            rplus=mask*(P[i+1]-P[i])-h*fp
            rminus=mask*(Q[i]-Q[i+1])-h*fm
            worst=max(worst,np.linalg.norm(rplus+rminus))
        assert worst<2e-11
        print(label,amp,'max shift',np.max(np.linalg.norm(c,axis=1)),'max force-cancel residual',worst,'max J',np.max([sum(K*abs(x)**2)for x in np.r_[P,Q]]))
        if amp==28.:
            jr=jacratio(P,Q,mask);rr=jacratio(Q[::-1],P[::-1],mask)
            assert abs(jr+rr)<1e-10
            print(label,'nonlinear log Jacobian ratio',jr,'reverse',rr)
 # Explicit globally capped extreme deterministic source: invertibility survives.
 mask=cameras('B');Z=np.array([state(70*(1+.04*np.sin(i/4)),.3+.06*i)for i in range(5)])
 P,Q,c=maps(Z,mask);assert np.max(abs(invert(P,mask,1)-Z))<2e-11
 print('outside Jcap deterministic inversion PASS',max(sum(K*abs(x)**2)for x in Z),np.max(np.linalg.norm(c,axis=1)))
