"""Independent projection and comparison-gate audit on CPU. No flag or trajectory."""
from pathlib import Path
import os,sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from itertools import product
import numpy as np
from scipy.special import rel_entr
here=Path(__file__).resolve().parent
root=here.parents[1]
src=here.parent/'gauge'
sys.path.insert(0,str(src))
import aligned
K=np.array([v for v in product(range(-3,4),repeat=3) if sum(t*t for t in v)<=9])
J=9*(K*K).sum(1);Q=1.+J
assert np.array_equal(J,aligned.K) and np.array_equal(K,aligned.wave)
V=np.where((J==27)|(J==81),-1.,1.)
T=np.where(J==45,1.,-1.)
high=np.flatnonzero(J[:61]==45)
assert len(high)==12
def space(x):
    d=np.zeros((15,15,15),complex)
    d[tuple(K.T)]=x
    y=np.fft.ifftn(d,norm='forward')
    assert abs(y.imag).max()<2e-11
    return y.real
def proj(u):return np.fft.fftn(u,norm='forward')[tuple(K.T)]
def score(x):
    # Pointwise cubic averaged over all 2^12 flips, using independent signs.
    l=space(x*(J!=45))
    z=[]
    for i in high:
        v=np.zeros_like(x);v[i]=x[i];v[122-i]=x[122-i]
        z.append(space(v))
    s=np.sum(np.square(z),axis=0)
    c=proj(l**3+3*l*s)
    for i,y in zip(high,z):
        t=proj(y*(3*l*l+3*s-2*y*y))
        c[i]=t[i];c[122-i]=t[122-i]
    return c/6
def actual(x):return proj(space(x)**3)/6
def dot(x,y):return float(np.vdot(x,y).real)
def form(x,gradient):return dot(x,gradient)/4
def drive(x):
    return .02*proj(sum(space(3j*d*x)**2 for d in K.T))
def clip(x,L):return x*min(1.,L/max(1e-90,np.linalg.norm(x)))
def shifts(x):
    f=drive(x)
    y=drive(x*(J!=45))*(J!=45);y[61]=f[61]
    return clip(f,7.5)-actual(x),clip(y,7.5)-score(x)
def real(x):return np.r_[np.sqrt(2.)*x[:61].real,x[61].real,np.sqrt(2.)*x[:61].imag]
def labels(x):
    M=[];N=[]
    for s in (T*T,T,V,T*V):
        m,n=shifts(s*x)
        M.append(real(s*m))
        N.append(real(s*n))
    return np.sqrt(.00025)*np.array(M),np.sqrt(.00025)*np.array(N)
def truegate(x,y):
    def g(z):return z*Q+actual(z)
    def v(z):return .5*dot(z,Q*z)+np.mean(space(z)**4)/24
    a=x-y+.001*g(y);b=y-x+.001*g(x)
    return v(x)-v(y)-(dot(a,a)-dot(b,b))/.004
def article(x,y):
    # Average over Gamma with entire sextic removed from the comparison.
    c,d=score(x),score(y)
    s=Q*x;t=Q*y
    return (form(x,c)-form(y,d)+.5*dot(y-x,c+d)
            +.00025*(dot(s,s+2*c)-dot(t,t+2*d)))
def test(fn,gain):
    rng=np.random.default_rng(np.random.SeedSequence([aligned.seed,0]))
    x=gain*aligned.fourier(rng.standard_normal((8,123)))/np.sqrt(J+1.6)
    M,N=map(np.stack,zip(*(labels(u) for u in x)))
    old=fn[1](x).transpose(1,0,2)
    err1=max(np.max(abs(M-old[:,:,2:125])),np.max(abs(N-old[:,:,125:])))
    assert err1<2e-11
    captured=[]
    def wrap(z,t):
        captured.append(t.copy())
        return fn[2](z,t)
    raw,s,hit=aligned.aligned(rng,x,(fn[0],fn[1],wrap),24)
    xi=captured.pop()
    assert xi.shape==(8,48,123)
    W,A,B,C=raw
    maxorth=mgate=msym=0
    for i,u in enumerate(x):
        n=np.array([clip(y,np.sqrt(.025)) for y in N[i]])
        g=np.vstack([M[i],n])
        delta=g[1:]-g[:1]
        _,d,r=np.linalg.svd(delta,full_matrices=False)
        assert d[-1]>1e-10
        z=np.stack([real(t) for t in xi[i]])
        pro=(z@r.T)@r
        maxorth=max(maxorth,np.max(abs(pro-pro[:1])),np.max(abs((z[:24]+z[24:])/2-pro[:1])))
        for l in (0,21,44):
            y=(1-.001*Q)*u+.001*shifts(u)[0]+np.sqrt(.002)*xi[i,l]
            b=article(u,y);c=article(V*u,V*y)
            ref=np.array([.3*dot(u,u)-form(u,actual(u)),truegate(u,y),b,c])
            mgate=max(mgate,np.max(abs(raw[:,i,l]-ref)))
            flip=np.ones(123);flip[high[0]]=flip[122-high[0]]=-1.
            msym=max(msym,abs(b-article(T*u,T*y)),abs(b-article(flip*u,flip*y)))
    p=-np.expm1(np.minimum(A,0))
    q=1-np.clip(np.exp(-.0025*np.logaddexp(0.,-(B+C)/.005)),.1,.999935)
    gap=rel_entr(p,q).mean(1)-rel_entr(p.mean(1),q.mean(1))
    assert np.all(gap>=-2e-13)
    assert max(mgate,maxorth,msym)<1e-9
    print('gain, clipped rows, M/N, centered complement, gates, symmetry, Jensen minimum',gain,hit,err1,maxorth,mgate,msym,float(gap.min()),flush=True)
    return hit
def run():
    fn=aligned.prepare()
    try:
        hits=[test(fn,t) for t in (1.,1.8,3.2)]
        assert max(hits)>0
    finally:fn[0]()
if __name__=='__main__':
    assert __debug__
    run()
