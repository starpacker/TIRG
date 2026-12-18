"""Deterministic Gaussian posterior identities, finite hidden label and gate controls."""
from itertools import product,combinations
from pathlib import Path
import sys,os
for u in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[u]='1'
import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss
from scipy.special import rel_entr
from mpmath import mp,iv
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'gauge'))
import support_fix as sf
from quad import bound
a=.008
b=.00175
c=.4119
walsh=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]])
def kl(p,q):return np.sum(rel_entr(p,q),axis=-1)
def scalar(h,s):
    if h<0 and abs(s)<-h:return -s*s/h
    return h+2*abs(s)
def price(M,N):
    D=(walsh@(M-N))/4
    value=-float('inf')
    for i,j in combinations(range(4),2):
        # Independent expansion, positive and negative endpoints both covered.
        E=N[i]-N[j]
        costs=[]
        for u in (.25,.5,1.,2.):
            x=D[0]@D[0]
            for p in range(1,4):
                h=sum(abs(D[p]@D[q]) for q in range(1,4))+u*abs(D[p]@E)-c*b
                x+=scalar(h,D[0]@D[p])
            h=E@E+sum(abs(d@E) for d in D[1:])/u-2*a
            x+=scalar(h,D[0]@E)
            costs.append(x)
        value=max(value,min(costs))
    return value
def fixed(M,N,old=False):
    G=np.vstack([walsh@(M-N)/4,N])
    fun=bound if old else sf.envelope
    return float(fun((G@G.T)[None],a,3*c*b)[0])
def support():
    # Physical cap on N. Include an exact zero slope and a positive quadratic.
    N=np.zeros((4,3))
    M=np.zeros_like(N)
    M[:,0]=.05*walsh[1]
    wrong=fixed(M,N,True)
    correct=fixed(M,N)
    assert abs(correct-(.05**2-c*b))<1e-15 and wrong<1e-15
    assert wrong+b*np.log(2)<.05**2  # r=t uniform on the two +1 labels
    print('zero-slope convex axis, original and corrected',wrong,correct)
    r=np.array([[3,1,1,1],[9,1,1,1],[1,1,1,1],[0,0,1,1],[1,0,0,0]],float)
    r=r/r.sum(1)[:,None]
    # Only finite-dimensional posterior points and artificial bounded vectors.
    rng=np.random.default_rng(8923738)
    r=np.vstack([r]+[rng.dirichlet(np.full(4,t),1024) for t in (.03,.5,3,300)])
    t=np.maximum(rng.dirichlet([.4]*4,len(r)),1e-100)
    t=t/t.sum(1)[:,None]
    J=kl(r,.25);C=kl(r,t)
    x=r@walsh[1:].T
    assert np.min(J-3*np.log(3)/8*np.sum(x*x,axis=1))>-1e-14
    assert np.min(C-.5*np.abs(r-t).sum(1)**2)>-1e-14
    n=0;low=100
    for k in range(96):
        u=rng.uniform(-1,1,(4,13))
        v=rng.uniform(-1,1,(4,13))
        M=.4*((k+1)/96)**3*u/np.linalg.norm(u,axis=1)[:,None]
        N=.15*v/np.linalg.norm(v,axis=1)[:,None] if k%2 else .5*M
        N=N/np.maximum(1,np.linalg.norm(N,axis=1)[:,None]/np.sqrt(.025))
        p=price(M,N)
        assert abs(p-fixed(M,N))<1e-13
        raw=np.sum((r@M-t@N)**2,axis=1)
        low=min(low,float(np.min(p+a*C+b*J-raw)))
        if p>.035:
            direct=r@(np.linalg.norm(M,axis=1)+np.sqrt(.025))**2
            assert np.min(direct-raw)>-1e-14
        n+=len(raw)
    assert low>-1e-13
    print('posterior support comparisons, minimum slack',n,low)
def finite_gate():
    # The label, hidden orthogonal coordinate, and accept flag are discrete.
    r=np.array([.55,0,.3,.15]);t=np.array([.25,.35,.15,.25])
    p=np.array([.1,.2,.3,.4])
    P=np.array([[.4,1,.3,.6],[.2,.9,.5,.5],[.1,.88,.22,.91],[.2,.3,.9,.5]])
    Q=np.array([.2,.7,.4,.6])
    A=P*p;B=Q*p
    A=np.column_stack((A,(1-P)@p))
    B=np.r_[B,(1-Q)@p]
    mass=r@A
    post=(A.T*r)/mass[:,None]
    C=mass@kl(post,t)-kl(r,t)
    J=mass@kl(post,.25)-kl(r,.25)
    I=kl(mass,B)
    true=r@kl(A,B)
    coarse=rel_entr(1-P,1-Q)@p-rel_entr((1-P)@p,(1-Q)@p)
    full=(rel_entr(P,Q)+rel_entr(1-P,1-Q))@p
    assert max(abs(C-J),abs(I+C-true),np.max(abs(full-coarse-kl(A,B))))<1e-14
    # Antithetic pairs with the correct marginal, no pairwise independence assumption.
    pairs=np.array([[0,3],[1,3],[2,3],[1,2],[2,2]])
    w=np.array([.2,.2,.4,.2,0])
    assert np.max(abs(np.bincount(pairs.ravel(),weights=np.repeat(w/2,2))-p))<1e-14
    H=rel_entr(1-P[:,pairs],1-Q[pairs]).mean(2)-rel_entr(1-P[:,pairs].mean(2),1-Q[pairs].mean(1))
    assert H.min()>-1e-14 and np.min(coarse-H@w)>-1e-14
    print('coarse gate I, C, J, true, full, conditional credit',I,C,J,true,r@full,r@(H@w))
def gaussian(scale):
    # Deterministic quadrature, four labels, single coordinate reveal, two priors.
    r=np.array([.51,.03,.2,.26]);t=np.array([.33,.16,.41,.1])
    M=np.array([.021,-.034,.071,-.029]);N=np.array([.033,.11,-.027,-.02])
    M*=scale;N*=scale
    v,w=hermgauss(60);w=w/np.sqrt(np.pi)
    def formula(s):
        p=np.exp(2*s*v[:,None]*M-(s*M)**2)*r
        q=np.exp(2*s*v[:,None]*N-(s*N)**2)*t
        x=p.sum(1);y=q.sum(1)
        P=p/x[:,None];T=q/y[:,None]
        I=kl(x*w,y*w)
        C=(x*w)@kl(P,T);J=(x*w)@kl(P,.25)
        dI=(x*w)@(P@M-T@N)**2
        dC=r@(M-N)**2-dI
        dJ=r@(M*M)-(x*w)@(P@M)**2
        return np.array([I,C,J]),np.array([dI,dC,dJ])
    z,u=leggauss(32)
    total=sum(w*((1+x)/2)*formula((1+x)/2)[1] for x,w in zip(z,u))
    f0,f1=formula(0)[0],formula(1)[0]
    assert np.max(abs(f1-f0-total))<2e-14
    U=fixed(M[:,None],N[:,None])
    assert (scale==1)==(U>.035)
    if U>.035:U=r@(np.abs(M)+np.sqrt(.025))**2
    h=r@(M-N)**2
    j=r@(M-M.mean())**2
    gaps=[]
    for l in range(16):
        s=(1-a)**l
        alpha=1-s;beta=alpha*b/a
        assert alpha+beta<1
        k=s*U+(1-s+a*s/2)*h+(beta+b*s/2)*j
        gaps.append(f0@[1,alpha+a*s,beta+b*s]+k-f1@[1,alpha,beta])
    assert min(gaps)>0
    print('Gaussian I,C,J increments',total,'maximum integration gap',np.max(abs(f1-f0-total)),'minimum potential slack',min(gaps))
if __name__=='__main__':
    assert __debug__
    support()
    finite_gate()
    gaussian(.25)
    gaussian(1)
