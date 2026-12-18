"""Static conditional rejection, no innovations or transition samples."""
import numpy as np
from functools import lru_cache
from itertools import product
n=123
h=.001
s=np.sqrt(2*h)
@lru_cache(None)
def basis(m=13):
    assert m>12
    legs=np.array([p for p in product(range(-3,4),repeat=3) if p>(0,0,0) and sum(k*k for k in p)<=9])
    q=np.r_[1,np.repeat(1+9*(legs**2).sum(1),2)]
    t=np.array(list(product(range(m),repeat=3)))
    angle=legs@t.T*(2*np.pi/m)
    D=np.vstack([np.ones(m**3),np.sqrt(2)*np.stack([np.cos(angle),np.sin(angle)],axis=1).reshape(-1,m**3)])
    assert len(q)==123 and sum(q)==6495 and q@q==408471
    assert abs(D@D.T/m**3-np.eye(123)).max()<1e-12
    return D,q,np.isin(q,[10,19,46])
def dot(x,y):return np.einsum('ij,ij->i',x,y)
def norm2(x):return dot(x,x)
def estimate(x,m=13):
    D,q,S=basis(m)
    N=m**3
    X=x@D
    gx=x*q+(X*(X*X))@D.T/(6*N)
    v=h*gx
    u=x-v
    U=u@D
    V=X-U
    b=u*q+(U*(U*U))@D.T/(6*N)
    BF=b@D
    ab=q*b+(BF*(U*U))@D.T/(2*N)
    w=np.exp(norm2(x)/2-norm2(X*X)/(24*N))
    op=82+np.sqrt(45*norm2(U*U)/N)/2
    tr2=408471+6495*norm2(u)+n/4*norm2(U*U)/N
    zero=h*(norm2(b)-norm2(gx))/4+dot(X*V,V*V)/(12*N)
    mu=zero+h*h*tr2/2
    var=h**3*norm2(ab)/2+h**4*op**2*tr2/2
    main=(mu+np.sqrt(mu*mu+var))/2
    rem=3*h*h*n*n*norm2(u)+15*s**6*n**3/36
    prod=h**2*((n*dot(b,u))**2+2*n*norm2(BF*U)/N)+15*s**6*n*n*norm2(b)/36
    grad=h/4*(2*np.sqrt(prod)+2*s*np.sqrt(tr2*rem)+rem)
    cub=s**3*np.sqrt(15)*n*np.sqrt(norm2(x))/24
    mix=s*s*np.sqrt((n*dot(x,v))**2+2*n*norm2(X*V)/N)/4
    end=s*np.sqrt(n*norm2(v)*norm2(X*V)/N)/(4*np.sqrt(2*np.pi))
    cap=-np.expm1(-(main+grad+cub+mix+end))
    H=norm2(gx[:,S])
    return w,H,cap,main,grad,cub+mix+end
def field(rng,count):
    _,q,_=basis()
    return rng.standard_normal((count,len(q)))/np.sqrt(q+1)
