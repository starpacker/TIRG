"""Independent calibrations of the Jensen denominator and Gaussian pair tilting."""
import numpy as np
from scipy.special import pdtr
from scipy.integrate import quad
from math import factorial,sqrt
from controls import old,ys
from itertools import product
def poly(x,n=32):
    s=np.ones_like(x)
    for k in range(n,0,-1):s=1+x*s/k
    return s/pdtr(n,n)
def finite(arm,g):
    K,C=old.chain(g)
    _,C0=old.chain(0)
    # Reference all-move matrix. The target keeps both branches and a nonuniform sink.
    U=C0.astype(float)
    U=U/U.sum(axis=1)[:,None]
    e=np.array([11,10,9]*2)[:,None]/11
    K=K.astype(float)*e/408
    C=C.astype(float)*e/408
    assert min(np.diag(K-C))>0
    G=-np.log(C/U)
    # Matrix and first derivative for the additive Jensen cost.
    M=np.block([[U,U*G],[np.zeros_like(U),U]])
    M48=np.linalg.matrix_power(M,48)
    M4=np.linalg.matrix_power(M,4)
    K48=np.linalg.matrix_power(K,48)
    K4=np.linalg.matrix_power(K,4)
    E=old.read(arm).astype(float)/10
    q0=(np.r_[np.ones(6),np.zeros(6)]/6)@M48
    z0=np.ones(6)/6@K48
    likelihood=[];ref=[];cost=[]
    # Product conditioned on the center gives an independent rank-six factorization.
    parts=[]
    for y in ys:
        v=q0.copy();z=z0.copy()
        for i,j in enumerate(y):
            if i:v=v@M4;z=z@K4
            v*=np.tile(E[:,j],2)
            z*=E[:,j]
        r=sum(v[:6])
        likelihood.append(sum(z));ref.append(r);cost.append(sum(v[6:])/r)
        left=(z0*E[:,y[0]])@K4
        left=(left*E[:,y[1]])@K4
        right=K4@(E[:,y[3]]*(K4@E[:,y[4]]))
        parts.append(left*E[:,y[2]]*right)
    i=np.array([ys.index(y[::-1]) for y in ys])
    p=np.array(likelihood);a=np.array(ref)
    m=(p+p[i])/2;d=(p-p[i])/2
    c=np.array(cost)
    H=(c+c[i])/2
    assert np.max(abs(a-a[i]))<1e-15 and abs(sum(a)-1)<1e-12
    assert np.min(m-a*np.exp(-H))>0
    u=.2*d/m
    P=poly(H)
    residual=np.sum((d-m*u)**2/m)
    pair=np.sum(P*(d-m*u)**2/a)
    B=np.array(parts)
    Z=((B-B[i])-u[:,None]*(B+B[i]))/2
    collision=np.sum(Z.T@((P/a)[:,None]*Z))
    assert abs(collision-pair)<1e-10*max(1.,pair)
    assert residual<=pair+1.25**2*np.exp(-32)/4
    print(arm,g,'E, pair, Jensen denominator max H',residual,pair,max(H))
    return p
def gauss_cov(theta):
    c=.8
    def T(i,j):
        t=(i-j)*theta
        return c**abs(i-j)*np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
    return np.block([[T(i,j) for j in range(5)] for i in range(5)])
def tilted(P,Q,A):
    I=np.linalg.inv
    V=I(I(P)+I(Q)-I(A))
    det=np.linalg.det
    return np.sqrt(det(V)*det(A)/(det(P)*det(Q))),V
def poly_mean(V,H,h,n):
    # Gaussian cumulants of h + y'Hy.
    L=np.linalg.cholesky(V)
    a=np.linalg.eigvalsh(L.T@H@L)
    v=[1.]
    for j in range(1,n+1):
        k=h*v[-1]+sum(2**(r-1)*np.sum(a**r)*v[-r] for r in range(1,j+1))
        v.append(k/j)
    return sum(v)/pdtr(n,n)
def gaussian(theta):
    noise=.15*np.eye(10)
    S=gauss_cov(0.)
    B=gauss_cov(theta);C=gauss_cov(-theta)
    I=np.linalg.inv
    A=S+noise
    # H(y) = E_ref[ (log psi_B^{-1} + log psi_C^{-1})/2 + log psi_S | y ].
    F=(I(B)+I(C)-2*I(S))/4
    R=S@I(A)
    V=S-R@S
    H=R.T@F@R;h=np.trace(V@F)
    P=B+noise;Q=C+noise
    # Exact Q via Fourier inversion of sech, independent of Jensen.
    L=np.linalg.cholesky(I((P+Q)/2))
    D=np.linalg.eigvalsh(L.T@((P-Q)/2)@L)[::]
    rho=np.sort(D)[5:]
    affinity=np.sqrt(np.prod(1-rho*rho))
    A0=quad(lambda t:2/np.cosh(np.pi*t)/np.sqrt(np.prod(1+4*rho*rho*t*t)),0,20,epsabs=1e-14)[0]
    truth=max(0,1-affinity*A0)
    pair=0.
    for p,q,weight in ((P,P,.25),(Q,Q,.25),(P,Q,-.5)):
        k,v=tilted(p,q,A)
        assert min(np.linalg.eigvalsh(v))>0
        pair+=weight*k*poly_mean(v,H,h,32)
    assert truth<=pair+1e-12
    print('rotation, true Q, paired polynomial bound before tail',theta,truth,pair)
    assert (pair>1e-8)==bool(theta)
def invisible():
    # The forward-to-reverse antisymmetric phase tilt leaves the symmetrized
    # background identical. Cauchy gives a positive diagonal paired norm.
    from scipy.special import jv
    for n,r,p,eta in [([30,30,30,-45,-45],sqrt(.2),1,.05),([0,90,-90,0,0],2,.001,.2)]:
        h=abs(np.array(n));u=h/r
        z=p*eta*np.exp(-.000748*u@u/4)*(np.prod(jv(h,h))-np.prod(jv(h[::-1],h)))/2
        assert abs(z)>1e-12
        print('phase n, paired norm Cauchy floor',n,z*z)
if __name__=='__main__':
    for arm in 'AB':
        p=finite(arm,1)
        q=finite(arm,-1)
        assert (np.max(abs(p-q))<1e-16)==(arm=='A')
    K,C=old.chain(0)
    assert (K==K.T).all() and (K.sum(1)==408).all()
    for t in (0,.01,.08):gaussian(t)
    invisible()
