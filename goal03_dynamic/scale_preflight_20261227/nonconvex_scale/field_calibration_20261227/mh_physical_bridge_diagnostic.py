"""Actual frozen R3 transition density on a deterministic accepted bridge fiber.
Not a physical trajectory, not a uniform certificate or average posterior bound.
The field is restricted to zero and conjugate k=(2,1,0) while fixing all
other coordinates at zero; due 2k,3k outside R3 the exact projected
quartic and KPZ force stay in this subspace."""
import numpy as np
from numpy.polynomial.legendre import leggauss
h=.001;K=45.;q=46.;g=.02;nu=.000224
a=np.array([.10,.12,-.10]);b=np.array([.15,.09,.02]);th=.12
def V(x):
    t=x[...,0];r2=(x[...,1:]**2).sum(-1)
    return .5*(t*t+q*r2)+(t**4+6*t*t*r2+1.5*r2*r2)/24
def G(x):
    t=x[...,0];r2=(x[...,1:]**2).sum(-1)
    return np.concatenate([(t+t**3/6+t*r2/2)[...,None],(q+t*t/2+r2/4)[...,None]*x[...,1:]],-1)
def F(x):
    x=np.asarray(x);v=np.zeros_like(x);v[...,0]=g*K*(x[...,1:]**2).sum(-1);return v
def H(x):
    x=np.asarray(x);t=x[...,0];v=x[...,1:];r2=(v*v).sum(-1)
    M=np.zeros(x.shape[:-1]+(3,3));M[...,0,0]=1+t*t/2+r2/2
    M[...,0,1:]=M[...,1:,0]=t[...,None]*v
    M[...,1:,1:]=(q+t*t/2+r2/4)[...,None,None]*np.eye(2)+.5*v[...,None]*v[...,None,:]
    return M
def DF(x):
    x=np.asarray(x);M=np.zeros(x.shape[:-1]+(3,3));M[...,0,1:]=2*g*K*x[...,1:];return M
def mv(A,d):return np.einsum('...ji,...j->...i',A,d)
def kx(x,y):
    d0=y-x+h*G(x);rev=x-y+h*G(y)
    p=mv(np.eye(3)-h*H(x)+h*DF(x),d0-h*F(x))/(2*h)
    gate=G(x)-rev/(2*h)-mv(np.eye(3)-h*H(x),d0)/(2*h)
    return p+(L(x,y)<0)[...,None]*gate
def ky(x,y):
    d0=y-x+h*G(x);rev=x-y+h*G(y)
    p=-(d0-h*F(x))/(2*h)
    gate=-G(y)+mv(np.eye(3)-h*H(y),rev)/(2*h)+d0/(2*h)
    return p+(L(x,y)<0)[...,None]*gate
def logq(x,y,active):
    d=y-x+h*G(x)-(h*F(x)if active else 0)
    return -(d*d).sum(-1)/(4*h)
def L(x,y):return V(x)-V(y)+logq(y,x,False)-logq(x,y,False)
def logk(x,y):return logq(x,y,True)+np.minimum(0,L(x,y))
def calculation(s,N,width,eps):
    pts,w=leggauss(N);m=(a[1:]+b[1:])/2
    grid=np.array(np.meshgrid(m[0]+width*pts,m[1]+width*pts,indexing='ij')).reshape(2,-1).T
    W=np.outer(w,w).ravel()*width**2
    obs=np.sqrt(s)*m/np.sqrt(nu)+np.array([.4,-.2])
    def logpost(x):
        X=np.column_stack([np.full(len(x),th),x])
        return logk(a,X)+logk(X,b)-.5*((obs-np.sqrt(s/nu)*x)**2).sum(1)
    p=logpost(grid);wt=np.exp(p-p.max())*W;wt/=wt.sum()
    z=grid/np.sqrt(nu);mean=wt@z;u=z-mean
    C=(u*wt[:,None]).T@u
    # centered differences at deterministic grid points; not interval proof
    scores=[]
    for i in range(2):
        d=np.zeros(2);d[i]=eps
        scores.append(np.sqrt(nu)*(logpost(grid+d)-logpost(grid-d))/(2*eps))
    fd=np.array(scores).T
    X=np.column_stack([np.full(len(grid),th),grid])
    T=np.sqrt(nu)*(ky(a,X)+kx(X,b))[:,1:]+np.sqrt(s)*obs-s*z
    # Kinks can be crossed by finite differences; compare weighted RMS.
    gradcheck=np.sqrt(np.sum(wt[:,None]*(T-fd)**2))
    J=(T*wt[:,None]).T@T
    X=(u*wt[:,None]).T@T
    third=np.einsum('n,ni,nj,nk->ijk',wt,u,u,u)
    eigen,R=np.linalg.eigh(C);inv=(R*eigen**(-1.5))@R.T
    rho=np.linalg.norm(third.reshape(4,2)@inv,2)**2
    vals=np.linalg.eigvalsh(C)
    Jinv=np.linalg.inv(J)
    D=np.linalg.eigvalsh(C-Jinv)
    return vals,np.linalg.eigvalsh(Jinv),rho,np.linalg.norm(X+np.eye(2)),D.min(),gradcheck
if __name__=='__main__':
    for s in (0.,.25,.5,1.):
        r=calculation(s,180,.32,2e-6);r2=calculation(s,230,.36,1e-6)
        print('s',s,'C eigen',r2[0],'J^-1 eigen',r2[1],'rho',r2[2], 'IBP error',r2[3],'min C-Jinv',r2[4],'analytic-FD score RMS',r2[5],'refinement covariance max abs',np.max(abs(r[0]-r2[0])))
