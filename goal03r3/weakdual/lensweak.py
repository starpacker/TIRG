"""Additive trial, no imports outside numpy. h is a physical Fourier increment.

density(x) -> (N,2,64), even minus one then odd, times 63,...,0.
series(x,h) -> (N,2,64,13), ordinary coefficients along x+s*h.
major(x,h) -> (N,2,13), maximum absolute coefficient over all times.
Fourier axes are integer lexicographic |k|<=3. All products use k,-k,
so h can be a holomorphic extension of a real Fourier field.
"""
import numpy as np
from functools import lru_cache
@lru_cache(None)
def tables():
    wave=np.array([(i,j,k) for i in range(-3,4) for j in range(-3,4) for k in range(-3,4) if i*i+j*j+k*k<=9])
    K=9*(wave**2).sum(1)
    Q=K+2.67010586735269
    h=.001
    p=.94
    a=np.sqrt(1-.002*Q)
    hsh=lambda x:(x+6)@np.array([169,13,1])
    cell=np.full(2197,-1,int)
    cell[hsh(wave)]=np.arange(123)
    out=cell[hsh(wave[:,None]+wave)]
    i,j=np.nonzero(out>=0)
    k=122-out[i,j]
    lookup=np.zeros((123,123),int)
    lookup[i,j]=np.arange(len(i))
    def sym(v):return (v+v[lookup[j,k]]+v[lookup[k,i]])/3
    f=.01*(K[i]+K[j]-K[k])
    c=((k==61)/Q[i])@f
    launch=sym(f*h*Q[k]*a[i]*a[j])*p
    decay=1-p*(1-a[i]*a[j]*a[k])
    idx=lookup[np.arange(123),np.arange(122,-1,-1)]
    W=[np.zeros(len(i))];A=[0.];D=[np.zeros(123)]
    for n in range(63):
        U=3*W[-1]
        V=f-U
        M=np.bincount(j,weights=4*U*V/Q[i],minlength=123)+(c-A[-1])*U[idx]+A[-1]*V[idx]
        D.append((1-2*h*p*Q)*D[-1]-.9*h*p*M)
        m=np.bincount(j,weights=V/Q[i],minlength=123)
        W.append(decay*W[-1]+launch+p*h*.83*((c-A[-1])/6+sym(m[j])))
        A.append((1-p*(1-a[61]))*A[-1]+p*h*Q[61]*c+p*h*.83*(m@(1/Q)))
    W,A,D=np.array(W[::-1]).T,np.array(A[::-1]),np.array(D[::-1]).T
    Lin=A-(3*(k==61)/Q[i])@W
    z=A**2/Q[61]+(6/(Q[i]*Q[j]*Q[k]))@(W**2)
    uniq,inv=np.unique(np.sort(np.column_stack((i,j,k)),axis=1),axis=0,return_inverse=True)
    C=np.zeros((len(uniq),64))
    np.add.at(C,inv,W)
    return (*uniq.T,C,Lin,z,np.ascontiguousarray(D),Q)
def density(x):
    i,j,k,C,Lin,z,D,Q=tables()
    x=np.asarray(x)
    assert x.ndim==2 and x.shape[1]==123
    u=(x[:,i]*x[:,j]*x[:,k]).real@C+x[:,61,None].real*Lin
    d=(abs(x)**2-1/Q)@D
    u2=u**2
    return np.stack((.5*(u2-z)+(u2*u2-6*z*u2+3*z*z)/24+d,u*(1-z/2)+u2*u/6),1)
def series(x,h):
    i,j,k,C,Lin,z,D,Q=tables()
    x,h=np.asarray(x),np.asarray(h)
    assert x.ndim==2 and x.shape==h.shape and x.shape[1]==123
    xx=x[:,i]*x[:,j]
    hx=h[:,i]*x[:,j]+h[:,j]*x[:,i]
    hh=h[:,i]*h[:,j]
    def mat(a,b):return a.real@b+1j*(a.imag@b)
    u=np.stack((mat(xx*x[:,k],C)+x[:,61,None]*Lin,
        mat(hx*x[:,k]+xx*h[:,k],C)+h[:,61,None]*Lin,
        mat(hh*x[:,k]+hx*h[:,k],C),mat(hh*h[:,k],C)),2)
    d=np.stack((mat(x*x[:,::-1]-1/Q,D),mat(2*h*x[:,::-1],D),mat(h*h[:,::-1],D)),2)
    def mul(a,b):
        out=np.zeros((*a.shape[:-1],a.shape[-1]+b.shape[-1]-1),complex)
        for i in range(a.shape[-1]):out[:,:,i:i+b.shape[-1]]+=a[:,:,i,None]*b
        return out
    u2=mul(u,u)
    e=mul(u2,u2)/24
    e[:,:,:7]+=u2*(.5-.25*z[:,None])
    e[:,:,:3]+=d
    e[:,:,0]+=-.5*z+.125*z*z
    o=np.zeros_like(e)
    o[:,:,:10]=mul(u,u2)/6
    o[:,:,:4]+=u*(1-z[:,None]/2)
    return np.stack((e,o),1)
def major(x,h):return abs(series(x,h)).max(2)
