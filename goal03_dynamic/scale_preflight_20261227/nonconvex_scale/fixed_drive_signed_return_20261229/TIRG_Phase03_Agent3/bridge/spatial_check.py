"""Check spatial.md by Gaussian integration, derivative identities and exact finite marginals."""
from itertools import product
import numpy as np
from scipy.special import roots_hermitenorm
from numpy.polynomial.legendre import leggauss

def gaussian(n):
    x,w=roots_hermitenorm(n)
    return x,w/np.sqrt(2*np.pi)

def mix(n,ng):
    # Joint non-Gaussian finite signal and direction, with a nontrivial label prior.
    # Directly integrate in the unshifted noise reference.
    x=np.array([-.45,.31,-.56,.19,.55])
    z=np.array([.46,.51,-.23,.32,-.31])
    e=np.array([1.,-1.,-1.,1.,1.])
    p=np.array([.23,.1,.37,.14,.16])
    a,b=gaussian(ng)
    w=(b[:,None]*b[None,:]).reshape(-1)
    y1=np.repeat(a,ng)[:,None]
    y2=np.tile(a,ng)[:,None]
    def calc(s,t):
        wt=p*np.exp(y1*np.sqrt(s)*x+y2*np.sqrt(t)*z-.5*(s*x*x+t*z*z))
        m=wt.sum(axis=1); wt/=m[:,None]; q=m*w
        assert abs(q.sum()-1)<2e-12
        h=wt@e
        ex=x-wt@x[:,None]; ez=z-wt@z[:,None]
        de=e-h[:,None]
        u=(wt*ex*de).sum(axis=1); v=(wt*ez*de).sum(axis=1)
        S=(wt*ex*ez).sum(axis=1); T=(wt*ex*ez*de).sum(axis=1)
        b=2*u*S*v
        return np.array([q@(h*h),q@(T*T),q@np.maximum(-b,0),q@np.maximum(b,0),q@(u*u),q@(v*v)])
    corners=calc(1,1)[0]-calc(1,0)[0]-calc(0,1)[0]+calc(0,0)[0]
    a,b=leggauss(n)
    ar=list(zip((a+1)/2,b/2))
    integral=sum(c*d*calc(s,t) for s,c in ar for t,d in ar)
    pieces=integral[1:4]
    pred=pieces@[1,1,-1]
    print(f'mixture n={n} ng={ng} signed corner={corners:.10g}, T/N/P={pieces}, error={abs(pred-corners):.2g}')
    ds=1e-4
    for s,t in [(.11,.4),(.3,.89),(.64,.15)]:
        diff=(calc(s,t+ds)[4]-calc(s,t-ds)[4])/(2*ds)
        v=calc(s,t)[1:4]@[1,1,-1]
        assert abs(diff-v)<1.e-9
    assert abs(pred-corners)<1e-9
    assert np.min(pieces)>1e-6
    return pieces

def duplicate(r):
    L=1/r
    y,w=gaussian(48)
    def get(a):
        return w@np.tanh(a+np.sqrt(a)*y)**2
    H=get(2*r*r)
    h=get(r*r/(1+L))
    bound=128*r**6
    assert 0<H-2*h-bound and H<=2*r*r
    print(f'r={r} H={H:.8g} two marginal sum={2*h:.8g} feedback lower={H-2*h-bound:.8g}')

def fifteen():
    # Exact discrete check of the telescoping pattern only, no diffusion claim.
    p=np.array([.18,.23,.24,.19,.16])
    seq=np.array([[1,4,7],[2,3,6],[1,3,7],[2,4,7],[1,4,6]])
    # uniform cyclic paths with state-dependent holding/transition.
    K=np.diag(1-.15/p)+np.diag(.15/p)@np.roll(np.eye(5),1,axis=1)
    assert np.max(abs(p@K-p))<1e-14
    x=np.array(list(product(range(5),repeat=5)))
    wt=p[x[:,0]]*K[x[:,:-1],x[:,1:]].prod(axis=1)
    data=seq[x]
    def H(cols):
        a=data.reshape(-1,15)[:,cols]; b=data[:,::-1].reshape(-1,15)[:,cols]
        w=2.**np.arange(len(cols))
        i=np.bincount(((a%2)@w).astype(int),weights=wt,minlength=2**len(cols))
        j=np.bincount(((b%2)@w).astype(int),weights=wt,minlength=len(i))
        return .5*np.sum((i-j)**2/np.where(i+j==0,1,i+j))
    a,b,c=[list(range(i,15,3)) for i in range(3)]
    ans=sum(H(z[:i])-H(z[:i-1])-H(z[i-1:i]) for z in (a,b,c) for i in range(2,6))
    ans+=H(a+b)-H(a)-H(b)+H(b+c)-H(b)-H(c)
    full=H(a+b+c)
    ans+=full-H(a+b)-H(b+c)+H(b)
    assert abs(ans-full)<1e-12 and full>1e-5
    print(f'15-block telescoping, full={full:.11g} error={abs(ans-full):.2g}')

if __name__=='__main__':
    p=mix(12,32);q=mix(18,48)
    assert max(abs(p-q))<5e-6
    for r in [.05,.01,.002]: duplicate(r)
    fifteen()

