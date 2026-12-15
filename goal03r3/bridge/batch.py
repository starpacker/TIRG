"""Quadrature of single-time conditional operators. No physical candidate or trajectory draws."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from terms import aux,pair,two,h,params,index as tri,norm
import force,numpy as np
from itertools import combinations
from pathlib import Path
here=Path(__file__).resolve().parent
q=force.K+2
a,b,c,U,V=params()
j=np.arange(4)[:,None]
s=c*a**(3-j)*b**j
t=c*b**(3-j)*a**j
cs=np.array([c*a**(3-j)*b**r for j in range(4) for r in range(j)])
es=np.array([c*b**(3-j)*a**r for j in range(4) for r in range(j)])
wr=np.array([3-r for j in range(4) for r in range(j)])/14
P=np.zeros((24,3,123))
for i in range(3):P[np.arange(24),i,tri[:,i]]=1/24
P=P.reshape(72,123)[:,force.vis]
def scalar(x,y):return (x.real*y.real+x.imag*y.imag).sum(1)
def metric(x,y,G,F):
    # q=K+2, b0=sqrt(h/2)(q x-G), b1=sqrt(h/2)F in real Fourier coordinates
    B0,B1=(q*x-G)*np.sqrt(h/2),F*np.sqrt(h/2)
    c00,c11,c01=norm(B0),norm(B1),scalar(B0,B1)
    d=1+np.sqrt(2/np.maximum(c00+c11,1e-100))
    if y is None:return B0,B1,d
    Y=(y-(1-h*q)*x)/np.sqrt(2*h)
    l0,l1=scalar(B0,Y),scalar(B1,Y)
    v,u,p=1+d*c00,1+d*c11,d*c01
    det=v*u-p*p
    R=np.sqrt(det)*np.exp(-.5*(d/det*(u*l0*l0-2*p*l0*l1+v*l1*l1)+c00)+l0)
    return np.stack((R*np.exp(l1-c11/2-c01),R*np.exp(-l1-c11/2+c01),R),axis=1)
def leg(x,y,raw):
    ux,uy,ell,Gx,Gy,F,J=raw
    alpha=np.exp(np.minimum(0,ell))[:,None,None,None]
    g=alpha*(ell<0)[:,None,None,None]*J[:,None,tri]
    X=x[:,None,tri]
    B=-Gx[:,None,tri]+np.array([1.,-1.,0.])[None,:,None,None]*F[:,None,tri]
    d=U*X+alpha*B+g
    z=V*pair(X,X)+alpha*(two(X,B)+h*pair(B,B))+two(g,(X+h*B+y[:,None,tri])/2)
    M=(d*pair(X,X)).real.mean(2)@s.T-(z*X).real.mean(2)@t.T
    M[:,0]-=.0026
    M[:,1]+=.0026
    r=metric(x,y,Gx,F)
    K=M*r[:,:,None]
    m=np.stack(((K[:,0]+K[:,1])/2,(K[:,0]-K[:,1])/2),axis=1)
    return m,d*r[:,:,None,None],z*r[:,:,None,None]
def prod(Y,average=True):
    # independent integrations, Hermitian real inner products
    v=np.stack([(Y[:,i].real*Y[:,j].real+Y[:,i].imag*Y[:,j].imag) for i,j in combinations(range(4),2)],axis=1)
    if average:v=v.mean(-2)
    else:v=v.sum(-1)
    return v.mean(1),(v[:,:3]*v[:,5:2:-1]).mean(1)
def statistics(X,views):
    m,d,z=[np.stack(y,axis=1) for y in zip(*views)]
    f=(m.sum(1)**2-(m*m).sum(1)).mean(-1)/12
    out=[m[:,:,1].mean((1,2)),f[:,0],f[:,1]]
    # Use only fixed + and passive for the other moments.
    for field in (d,z):
        u,v=prod(field[:,:,[0,2]])
        out.extend(q[:,i,j] for q in (u,v) for i in range(2) for j in range(3))
    # Residual gradient, common (3-r)/14 averaging.
    g=0
    for C,E,w in zip(cs,es,wr):
        R=two(X[:,None,tri],d[:,:,0]*C)-E*z[:,:,0]
        Y=R.reshape(len(R),4,72)@P
        g=g+w*np.array(prod(Y,False))
    out.extend(g)
    return np.stack(out,axis=1)
def integrals(fn,rng,n):
    x=aux(rng,n)/np.sqrt(q)
    Ux,_,_,G,_,F,_=fn(x,x)
    B0,B1,d=metric(x,None,G,F)
    views=[]
    for _ in range(4):
        z=aux(rng,n)
        u,v=rng.normal(size=(2,n))*np.sqrt(d)
        y=(1-h*q)*x+np.sqrt(2*h)*(z+u[:,None]*B0+v[:,None]*B1)
        views.append(leg(x,y,fn(x,y)))
    w=np.exp(.5*norm(x)-Ux)
    return w[:,None]*statistics(x,views),w
if __name__=='__main__':
    import time,sys
    meta,fn=force.prepare()
    rng=np.random.default_rng(892316)
    now=time.perf_counter()
    blocks=[integrals(fn,rng,256) for _ in range(int(sys.argv[1]))]
    X,w=[np.concatenate(B) for B in zip(*blocks)]
    print('time',time.perf_counter()-now,len(X))
    print('normalizer',w.mean(),w.max())
    for j,Y in enumerate(X.T):
        print(j,*['%.6g'%q for q in (Y.mean()/w.mean(),Y.std(),Y.min(),Y.max())])
