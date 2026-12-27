"""Conditional nonlinear MALA gate small-ball bound on the original highest shell.
No new physical trajectories. Formula applies to arbitrary fixed source and
conditional other Gaussian proposal coordinates. Numerical fixtures are deterministic.
"""
from collections import Counter,defaultdict
from itertools import product
from math import factorial,comb,sqrt,gamma,pi
import numpy as np
from mh_local_affine_check import wave,K,idx,N,n,h,g,field,restrict,model,state,data,logq
from mpmath import iv
Q=K+1;lam=82
W=[tuple(k) for k in wave]; S=[k for k,e in zip(W,Q)if e==lam]
assert len(S)==30
A=np.array(S);v=2*h*len(S)
def plus(k,l):return tuple(x+y for x,y in zip(k,l))
def minus(k,l):return tuple(x-y for x,y in zip(k,l))
counts={0:Counter({(0,0,0):1})}
for d in range(1,5):
    c=Counter()
    for k,w in counts[d-1].items():
        for l in S:c[plus(k,l)]+=w
    counts[d]=c
assert all(sum(counts[d].values())==len(S)**d for d in counts)
D=Counter()
for k in W:
 for l in S:D[plus(k,l)]+=1
def fft(a):return np.fft.fftn(a)/N
def coeff(a,k):return a[tuple(x%n for x in k)]
def localnorm(f,d):
    F=fft(f)
    # Frequency support of f is <=6 coordinatewise; no alias in 13-grid.
    return sqrt(factorial(d)*(2*h)**d*sum(cnt*abs(coeff(F,k))**2 for k,cnt in counts[d].items() if max(map(abs,k))<=6))
def chaoscost(x,mu):
    X=field(x);M=field(mu);QM=field(Q*mu)
    # E[y G_y] = mu Qmu + lambda*v + mu E[N_y] + .5 (Pi*C)*(mu²+v).
    A0=restrict(M**3+3*v*M)
    mu2=fft(M*M+v); conv=np.zeros((n,n,n),complex)
    for k,c in D.items():
        if max(map(abs,k))<=6:
            conv[tuple(j%n for j in k)]=2*h*c*coeff(mu2,k)
    pc=(np.fft.ifftn(conv)*N).real
    b=M*(M-X)+v-h*(M*QM+lam*v+M*field(A0)/6+.5*pc)
    B=fft(b)
    # Gershgorin, practical bound for largest eigenvalue on shell.
    bmax=max(coeff(B,(0,0,0)).real+sum(abs(coeff(B,minus(k,l))) for l in S if l!=k) for k in S)
    kappa=h*lam**2/2-bmax/2
    # Independent affine terms never weaken the characteristic-modulus bound.
    c=(gamma(len(S)/4-.5)/(4*h*kappa*sqrt(pi)*gamma(len(S)/4))) if kappa>0 else np.inf
    # Local cubic and quartic high Gaussian chaos; exact Parseval by shell counts.
    c3=(4*M-2*X)/24-h*(QM+3*lam*M)/12
    c4=1/24-h*lam/12
    local={3:localnorm(c3,3),4:abs(c4)*sqrt(24*(2*h)**4*counts[4][(0,0,0)])}
    Fmu=fft(M)
    def vector_norm(mult,d):
        return sqrt(mult**2*factorial(d)*(2*h)**d*sum(
         cnt*abs(coeff(Fmu,k0))**2
         for k in W for l,cnt in counts[d].items()
         for k0 in [minus(k,l)] if max(map(abs,k0))<=3))
    # A_j = Pi Wick expansion of y^3, no /6 yet.
    a=[np.linalg.norm(A0),sqrt(9*(2*h)*sum(abs(coeff(mu2,minus(k,l)))**2 for k in W for l in S)),
       vector_norm(3,2),sqrt(6*(2*h)**3*sum(counts[3][k] for k in W))]
    # Product formula for vector Gaussian homogeneous chaoses. Keep only degrees >=3.
    nonlocal_hi=defaultdict(float)
    for j in range(4):
      for k in range(4):
       for r in range(min(j,k)+1):
        d=j+k-2*r
        if d<3:continue
        if (j,k,r)==(0,3,0)or(j,k,r)==(3,0,0):
            # exact 0 x 3 term from A0 Fourier amplitudes.
            z=sqrt(6*(2*h)**3*sum(counts[3][i]*abs(A0[idx[i]])**2 for i in W))
        else:
            z=factorial(r)*comb(j,r)*comb(k,r)*sqrt(factorial(d)/(factorial(j)*factorial(k)))*a[j]*a[k]
        nonlocal_hi[d]+=z
    ell={d:local.get(d,0)+h/144*nonlocal_hi[d] for d in range(3,7)}
    sig=sqrt(sum(t*t for t in ell.values()))
    # If |R|>eta via Chebyshev and L2 quadratic density c.
    eta=(sig**2/c)**(1/3) if np.isfinite(c)and c>0 and sig>0 else np.inf
    flip=min(1.,2*c*eta+sig**2/eta**2)if np.isfinite(eta) else 1.
    return dict(bmax=bmax,kappa=kappa,density=c,local3=local[3],local4=local[4],a=a,nonlocal_degree=dict(nonlocal_hi),remainderL2=sig,eta=eta,gate_sign_discrepancy=flip)
def loggate(x,y):
    V,m=data(x,False);U,n0=data(y,False)
    return V-U+logq(n0,x)-logq(m,y)
def polynomial(x,y):
    _,G,_=model(x);_,J,_=model(y);X=field(x);Y=field(y)
    return np.mean((X+Y)*(Y-X)**3)/24+h/4*(np.vdot(G,G).real-np.vdot(J,J).real)
def check_deriv(x,y):
    eps=1e-5
    e=np.zeros_like(x);k=S[0];e[idx[k]]=1/sqrt(2);e[idx[tuple(-i for i in k)]]=1/sqrt(2)
    _,G,_=model(y);_,F,_=model(x);d=y-x;Y=field(y)
    Hv=lambda z:Q*z+restrict(Y*Y*field(z))/2
    grad=(F-G+Hv(d)-h*Hv(G))/2
    Hdiag=(restrict(Y*field(d)*field(e))-h*restrict(Y*field(G)*field(e))-h*Hv(Hv(e)))/2
    true1=(loggate(x,y+eps*e)-loggate(x,y-eps*e))/(2*eps)
    true2=(loggate(x,y+eps*e)+loggate(x,y-eps*e)-2*loggate(x,y))/eps**2
    assert abs(true1-np.vdot(grad,e).real)<2e-8
    assert abs(true2-np.vdot(Hdiag,e).real)<1e-4
if __name__=='__main__':
    iv.dps=50
    # Pure harmonic reference worst density uniform in conditional affine mean.
    # Gamma(7)/Gamma(15/2)=6! 4^7 7!/(14! sqrt(pi)).
    exact=iv.mpf(factorial(6)*4**7*factorial(7))/(4*iv.mpf('.003362')*iv.pi*factorial(14))
    print('exact harmonic max density',exact,'n_high',len(S),'C4 zero count',counts[4][(0,0,0)],'C3 retained count',sum(counts[3][k]for k in W))
    for scale in (.8,2.,4.,8.):
        x=state(scale,.3)
        # Deterministic known conditional Gaussian means, no innovation sampling.
        _,mu=data(x,True)
        # Perturb lower, conditioned coordinates only.
        z=state(.3,.6)
        z[Q==lam]=0
        mu=mu+z
        y=mu+state(.55,.9)
        assert abs(loggate(x,y)-polynomial(x,y))<2e-11
        check_deriv(x,y)
        print('fixture',scale,chaoscost(x,mu))
