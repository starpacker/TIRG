"""Independent charge and moment tests, without any Markov or proposal draws."""
from fractions import Fraction as F
from itertools import product
from math import factorial
import numpy as np
from scipy.special import roots_laguerre,ive
def full():
    wave=[k for k in product(range(-3,4),repeat=3) if 0<sum(x*x for x in k)<=9]
    dot=lambda k:sum(x*y for x,y in zip(k,(1,7,49)))
    assert len(wave)==122 and len(set(map(dot,wave)))==122
    assert all(dot(k)!=0 for k in wave)
    ds=[dot(k) for k in wave if dot(k)>0]
    assert len(ds)==61
    for m in range(-400,401):
        for d in ds:
            for k in (d,-d):
                assert d+abs(m-k)>=abs(m)
    for ex in product(range(6),repeat=3):
        if not sum(ex):continue
        v=np.array((1,8,9))
        z=sum((F(int(t*t*w),int(v@ex))*np.prod([factorial(k-(i==j)) for j,k in enumerate(ex)],dtype=object) for i,(t,w) in enumerate(zip(ex,v)) if t),F(0))
        assert z==np.prod([factorial(k) for k in ex],dtype=object)
    print('full modes, positive charges and mixed monomials',len(wave)+1,len(ds),6**3-1)
def gram(n,m,lam):
    # z,w circular complex N, charges 1 and 3. Tilt by exp(-lam*mean Re(z exp(it)+w exp(3it))^4).
    v,p=roots_laguerre(n)
    x,y=v[:,None],v[None,:]
    d=lam*(3*(x*x+y*y)/8+1.5*x*y)
    s=.5*lam*np.sqrt(x**3*y)
    assert np.min(d-s)>=0
    mu=p[:,None]*p[None,:]*np.exp(s-d)
    Z=np.sum(mu*ive(0,s))
    b=np.arange(m//3+1)
    T=[x**((m-3*j)/2)*y**(j/2)/np.sqrt(float(factorial(m-3*j)*factorial(j))) for j in b]
    return np.array([[np.sum(mu*f*g*ive(abs(i-j),s))*((-1.)**(i-j))/Z for i,f in enumerate(T)] for j,g in enumerate(T)])
def check():
    for m in (3,6,9,12):
        E=gram(64,m,0.)
        X=gram(64,m,.1)
        Y=gram(144,m,.1)
        v=np.linalg.eigvalsh(Y)
        print('charge, bare error, cross, convergence, min/max eigenvalues',m,np.max(abs(E-np.eye(len(E)))),Y[0,1],np.max(abs(X-Y)),v[0],v[-1])
        assert np.max(abs(E-np.eye(len(E))))<1e-12 and np.max(abs(X-Y))<1e-8
        assert -1<Y[0,1]<-1e-6 and 0<v[0]<v[-1]<1
if __name__=='__main__':full();check()
