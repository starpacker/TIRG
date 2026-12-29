"""Finite-dimensional checks only. No trajectory or M1 data are used."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.linalg import expm
from static_bounds import delta,psi,exponential_data,combination_interval

rng=np.random.default_rng(304712)
ts=.004*np.arange(1,5)
def gram(u,v,q): return np.einsum('tki,tkj,t->ij',u,v,q)
def samples(fn,t): return np.stack([fn(s) for s in t])
def normerr(a,b): return float(np.max(np.abs(a-b))/(1+np.max(np.abs(a))+np.max(np.abs(b))))
def psd(a):
    assert np.linalg.eigvalsh((a+a.T)/2)[0]> -2e-10*(1+np.linalg.norm(a))

def test(lam):
    # A nonnormal chain in stationary orthonormal coordinates
    n=7
    rates=rng.exponential(7.0,size=(n,n))
    L=rates-np.diag(np.sum(rates,axis=1))
    pi=np.linalg.solve(L.T+np.ones_like(L),np.ones(n))
    r=np.sqrt(pi)
    L=r[:,None]*L/r[None,:]
    assert np.linalg.norm(L@L.T-L.T@L)>1
    D=-(L+L.T)/2
    J=(L-L.T)/2
    K=D+lam*np.eye(n)
    d,V=np.linalg.eigh(K)
    B=(V*np.sqrt(d))@V.T
    N=(V/np.sqrt(d))@V.T
    f=rng.normal(size=(n,2)); f-=np.outer(r,r@f)
    sig=f.T@f
    F=np.array([delta(f.T@expm(T*L)@f) for T in ts])
    rates=np.array([30.,62.])
    def trial(t):return f*np.exp(-t*rates)
    def cmp(t):return expm(-D*t)@f
    def p(t):return expm(L*t)@f
    def X(t):return np.exp(-lam*t)*N@J@cmp(t)
    nodes,wt=np.polynomial.legendre.leggauss(16)
    s=np.concatenate([(nodes+1)*.002+i*.004 for i in range(4)])
    q=np.tile(wt*.002,4)
    x=samples(X,s)
    w=x-2*samples(lambda t:np.exp(-lam*t)*B@(p(t)-cmp(t)),s)
    f1=[]; y=[]; errors=[]
    for i,T in enumerate(ts):
        keep=s<T
        integ=lambda u,v:gram(u[keep],v[keep],q[keep])
        G=integ(x,x)
        a=np.array([1.2,-.4]);b=np.array([-.8,1.7])
        A=(expm(L*T)+expm(L.T*T))/2
        assert (np.linalg.det(np.stack((a,b)))*F[i])**2<=2*np.exp(2*lam*T)*(np.linalg.norm(f@a)**2-np.exp(-2*lam*T)*np.linalg.norm(A@f@a)**2)*(b@G@b)+1e-11
        d0,Z=np.linalg.eigh(sig);U=(Z/np.sqrt(d0))@Z.T
        assert F[i]**2<=2*np.exp(2*lam*T)*np.linalg.det(sig)*np.linalg.eigvalsh(U@G@U)[0]+1e-11
        y.append(samples(lambda t:X(T-t) if t<T else np.zeros_like(f),s))
        z=samples(lambda t:cmp(T-t),s)
        f1.append(2*integ(z,samples(lambda t:J@cmp(t),s))[0,1])
        assert abs(F[i]-f1[-1])<=np.exp(lam*T)*np.sqrt(np.linalg.det(G))+1e-11
        E=np.exp(-lam*T)*(p(T)-cmp(T))
        errors.append(normerr(integ(w,w)+2*E.T@E,G))
        errors.append(normerr(.5*delta(integ(y[-1],w)),np.exp(-lam*T)*(F[i]-f1[-1])))
    Xb=np.column_stack([f,L@f])
    lo,hi,Delta,M=exponential_data(Xb.T@Xb,rates,lam)
    P=samples(lambda t:np.exp(-lam*t)*(L@trial(t)+trial(t)*rates),s)

    W=samples(lambda t:np.exp(-lam*t)*(N@(L@trial(t)+trial(t)*rates)-2*B@(p(t)-trial(t))),s)
    Bs=[];Ys=[]
    for T in ts:
        Bs.append(samples(lambda t:np.exp(-lam*(T-t))*(L@trial(T-t)-trial(T-t)*(rates+2*lam)) if t<T else np.zeros_like(f),s))
        Ys.append(samples(lambda t:np.exp(-lam*(T-t))*N@(L.T@trial(T-t)+trial(T-t)*rates) if t<T else np.zeros_like(f),s))
    Z=np.concatenate(Bs+[P],axis=2)
    Y=np.concatenate(Ys,axis=2)
    H=gram(N@Z,N@Z,q)
    C=gram(Y,W,q)
    psd(H-lo);psd(hi-H)
    psd(np.block([[H[:8,:8]+Delta,C],[C.T,H[8:,8:]]]))
    errors.append(normerr(H[:8,:8]+Delta,gram(Y,Y,q)))
    errors.append(normerr(gram(Z,Z,q)/lam,hi))
    Mphi=f.T@K@f
    errors.append(normerr(gram(f.T@Z,np.linalg.inv(Mphi)@f.T@Z,q),lo))
    for i,T in enumerate(ts):
        col=(H[:8,8:]+C)[2*i:2*i+2]
        errors.append(normerr(F[i],M[i]-.5*np.exp(lam*T)*delta(col)))
    for coeff in np.vstack((np.eye(4),rng.normal(size=(12,4)))):
        lhs=abs((coeff*np.exp(-lam*ts))@(F-f1))
        yc=sum(b*t for b,t in zip(coeff,y))
        assert lhs<=.5*psi(gram(yc,yc,q),gram(x,x,q))+1e-11
        left,right=combination_interval(lo,hi,Delta,M,lam,coeff)
        assert left-1e-11<=coeff@F<=right+1e-11
    return max(errors)

errors=[test(lam) for lam in [2.,10.,30.,60.,120.,240.]]
assert max(errors)<5e-11
print('PASS 6 nonnormal chains, 24 lag values, 96 joint tests, formulas (1)-(8)')
print('maximum scaled identity residual %.3e' % max(errors))
eps=1.e-4
A=np.array([[1.,1.],[0.,eps]])
g=A.T@A
ratio=np.sqrt(np.linalg.det(g)/(g[0,0]*g[1,1]))
assert abs(ratio/eps-1)<1e-7
print('near-collinear two-column determinant / product of norms = %.7e' % ratio)
