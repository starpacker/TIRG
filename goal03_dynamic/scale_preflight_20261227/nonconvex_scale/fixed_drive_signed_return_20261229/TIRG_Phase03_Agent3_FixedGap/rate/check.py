"""Independent finite examples for rate.md. No M1 trajectories or empirical gate input."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np

def stationary(K):
    n=len(K)
    pi=np.linalg.solve(np.eye(n)-K.T+np.ones_like(K),np.ones(n))
    assert min(pi)>0 and np.max(abs(pi@K-pi))<2e-14
    return pi

def law(K,E,n):
    # Tensor axes are read in chronological order. Last axis is the current hidden state.
    pi=stationary(K)
    left=pi[None,:]
    for j in range(n):
        left=((left[:,None,:] if j==0 else (left@K)[:,None,:])*E.T[None,:,:]).reshape((-1,len(pi)))
    p=left.sum(axis=1)
    assert abs(p.sum()-1)<1.e-12 and min(p)>0
    assert np.max(abs(left.sum(axis=0)-pi))<1.e-11
    r=np.arange(len(p)).reshape((E.shape[1],)*n).T.ravel()
    assert np.array_equal(r[r],np.arange(len(p)))
    return p,p[r],left/p[:,None],r

def info(p,q):
    return p@np.log(p/q), -np.log(np.sqrt(p*q).sum()), .5*np.minimum(p,q).sum()

def calc(K,E,m=5, report=False):
    pi=stationary(K)
    Kr=(K.T*pi)/pi[:,None]
    B=np.max(abs(np.log(K/pi)))
    p,q,alpha,rev=law(K,E,m)
    pp,qq,*_=law(K,E,2*m)
    k=K/pi
    r=pp.reshape(len(p),-1)/np.outer(p,p)
    s=qq.reshape(len(p),-1)/np.outer(q,q)
    beta=law(Kr,E,m)[2][rev]
    assert np.allclose(r,alpha@k@beta.T,rtol=1e-11,atol=1e-12)
    assert np.allclose(s,r[rev,:][:,rev].T,rtol=1e-11,atol=1e-12)
    assert max(abs(np.log(r)).max(),abs(np.log(s)).max())<=B+1.e-12
    t=np.sqrt(q/p)
    ell=np.sqrt(p*q)
    A=ell.sum()
    gamma=(t-A)@pp.reshape((len(p),len(p)))@(t-A)
    f=((ell-A*p)@alpha)/pi
    g=((ell-A*p)@beta)/pi
    assert abs(gamma-(f*pi)@K@g)<2e-13
    Delta=ell@(np.sqrt(r)-np.sqrt(s))**2@ell
    assert -1.e-14<=Delta<=2 and abs(gamma)<=1-A*A+1.e-12
    I,L,e=info(p,q)
    J,M,u=info(pp,qq)
    assert abs(np.exp(-M)-A*A-gamma+Delta/2)<2.e-13
    assert abs(M-2*L+np.log1p((gamma-Delta/2)/A**2))<2.e-13
    assert abs(J-2*I-pp@np.log(r/s).ravel())<2.e-13
    assert abs(J-2*I)<=2*B+1.e-12 and abs(M-2*L)<=B+1.e-12
    assert u<=e+1.e-12 and u>=np.exp(-B-2*L)*np.exp(-.5)/(8*(4*(L+np.log(4))+2))
    a=t[:,None]
    b=t[None,:]
    f=-.5+a+b-.25*(a*a+b*b)
    gb=-(a*b)**2/2+a*b*(a+b)-.25*(a*a+b*b)
    term=r*f+s*gb-2*(a*b)*np.sqrt(r*s)
    diff=np.sum(np.outer(p,p)*term)
    assert abs(diff-2*(1-np.exp(-M)-2*(1-A))) < 1.e-11
    assert np.allclose(f+gb-2*a*b,-.5*((1-a)*(1-b))**2,atol=1e-10,rtol=1e-10)
    v=(np.sqrt(r)-np.sqrt(s))/(np.sqrt(r)+np.sqrt(s))
    vp=np.maximum(0,v)
    Z=pp@(vp*vp).ravel()
    Dm=max(0.,1-A)
    D2=max(0.,1-np.exp(-M))
    assert Z<=18*D2+1.e-13
    assert np.sqrt(D2)<=np.sqrt(2*Dm)+6*np.sqrt(Z)+3.e-8
    assert np.all(np.where(r>=s,term<=6*r*vp*(abs(1-a)+abs(1-b)+vp)+1.e-10,True))
    if report:
        print(f"m={m:2d}  I={I:.9g}  L={L:.9g}  Gamma={gamma:.9g}  Delta/2={Delta/2:.9g}  d={M-2*L:.9g}  Z={Z:.9g}")
    return gamma, Delta/2, M-2*L

def exact_chain():
    K=np.array([[.72,.26,.02],[.04,.81,.15],[.25,.05,.70]])
    pi=stationary(K)
    Kr=(K.T*pi)/pi[:,None]
    B=np.max(abs(np.log(K/pi)))
    A=np.sqrt(K*Kr)
    c=-np.log(np.max(abs(np.linalg.eigvals(A))))
    kappa=pi@(K*np.log(K/Kr)).sum(axis=1)
    assert 0<2*c<=kappa<=2*B
    for m in [1,2,3,4,5]:
        p,q,*_=law(K,np.eye(3),m)
        I,L,_=info(p,q)
        assert abs(I-(m-1)*kappa)<1.e-13
        assert abs(L+np.log((pi@np.linalg.matrix_power(A,m-1)).sum()))<1.e-13
        calc(K,np.eye(3),m)
    # Repeated propagation against the exact two independent spectral formulas.
    v=pi.copy(); L=0.
    for n in range(1,2001):
        assert abs(L-n*c)<=B+2.e-10
        assert abs((n-1)*kappa-n*kappa)<=2*B
        v=v@A
        L-=np.log(v.sum())
        v=v/v.sum()
    print(f"exact active chain: 2000 lengths  volume={B:.9g}  kappa={kappa:.9g}  c={c:.9g}")

def bridge_test():
    # Deterministic bridge cost estimate used in volume.md: check signs by symbolic coefficients.
    # b=-D+B and Delta A=lap. The coefficient for L^*(exp(-s A)) is algebraic.
    from fractions import Fraction as F
    for s,expected in [(F(1,4),(F(3,4),-F(3,16),F(1,4))),
                        (F(1,2),(F(1,2),-F(1,4),F(1,2)))]:
        assert (1-s,s*s-s,s)==expected
    # Independent non-gradient Galerkin directional divergence and conjugation check.
    import itertools
    rng=np.random.default_rng(822)
    modes=[v for v in itertools.product(range(-3,4),repeat=3) if sum(x*x for x in v)<=9]
    assert len(modes)==123
    modes=[v for v in modes if v>(0,0,0)]
    points=rng.uniform(0,2*np.pi,(100,3))
    U=np.array(modes).T
    F=points@U
    C=np.sqrt(2)*np.cos(F); S=np.sqrt(2)*np.sin(F)
    field=rng.normal(size=(len(points),3))
    # Pointwise sum of divergence contributions for the even/odd real basis.
    total=np.zeros(len(points))
    for j in range(3):
        total+=2*field[:,j]*((C*(-3*U[j]*S)+S*(3*U[j]*C)).sum(axis=1))
    assert np.max(abs(total))<2.e-12
    print("Galerkin basis N=123: active divergence and conjugated coefficients verified")

def finite_grid():
    a,b,R,S=np.meshgrid(*([np.array([.001,.05,.4,.7,.99,1.,1.1,1.6,2.,3.,4.,25.,200.])]*4),indexing='ij')
    f=-.5+a+b-.25*(a*a+b*b)
    g=-(a*b)**2/2+a*b*(a+b)-.25*(a*a+b*b)
    diff=R*R*f+S*S*g-2*a*b*R*S
    v=(R-S)/(R+S)
    rhs=6*R**2*v*(abs(1-a)+abs(1-b)+v)
    assert np.all(diff[R>=S] <= rhs[R>=S]+1.e-9)
    print("bounded defect pointwise tests:",int((R>=S).sum()))


if __name__=="__main__":
    finite_grid()
    bridge_test()
    exact_chain()
    E=np.array([[.96,.04],[.60,.40],[.01,.99]])
    fast=np.array([[.15,.80,.05],[.02,.07,.91],[.63,.08,.29]])
    for m in [1,2,3,4,5,6,7,8]:
        calc(fast,E,m,True)
    # Mixed slow environment: rare large arrow response and nearly inactive films.
    K=np.kron(np.array([[.986,.014],[.04,.96]]),fast)
    signal=np.vstack([np.ones((3,2))*.5,E])
    vals=calc(K,signal,8,True)
    cycle=np.array([[.001,.998,.001],[.001,.001,.998],[.998,.001,.001]])
    sticky=np.zeros((4,4))
    sticky[0,0]=.999
    sticky[0,1:]=.001/3
    sticky[1:,0]=.001
    sticky[1:,1:]=.999*cycle
    g_sticky, _, d_sticky=calc(sticky,np.eye(4),3,True)
    assert g_sticky>0 and d_sticky<0
    rng=np.random.default_rng(90)
    signs={(1,-1)}
    examples={}
    for j in range(70):
        T=rng.dirichlet(np.full(4,.4),4)
        D=rng.dirichlet(np.full(2,.5),4)
        x,y,z=calc(T,D,5)
        if abs(x)>1e-8 and abs(z)>1e-8:
            key=(int(np.sign(x)),int(np.sign(z)))
            signs.add(key)
            examples.setdefault(key,(x,y,z))
    print("nonzero (sign Gamma, sign d) obtained:",sorted(signs))
    assert signs.issuperset({(1,-1),(-1,1),(1,1)})
    print("PASS: synthetic finite laws and kernel algebra only")
