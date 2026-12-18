"""Independent static integrand: rank-123 real Gaussian, Fourier FFT and signed edge sums."""
from pathlib import Path
import os,sys,json
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from functools import lru_cache
src=Path(__file__).resolve().parents[1]/'b_time'
sys.path.insert(0,str(src))
import formal as m
from fiber import b
tri=m.tri
k=b.force.wave
K=9*(k*k).sum(1)
Q=K+1;q=K+2
assert np.all(k[tri].sum(1)==0)
assert np.all(K[tri]==np.array([9,18,45]))
for j in range(3):
    assert np.array_equal(*[np.sort(x) for x in (np.unique(tri[:,j]),np.flatnonzero(K==(9,18,45)[j]))])
    assert len(set(np.unique(tri[:,j],return_counts=True)[1]))==1
    i=(j+1)%3
    pair=set(zip(tri[:,i],tri[:,j]))
    assert len(pair)==24 and pair.isdisjoint((u,122-v) for u,v in pair)
h=.001;s=np.sqrt(.002)
U=.975*(K[tri[0]]+2.67)
a=1-h*U
V=np.prod(a)/a
c=np.array([-.115,0.,-.92])
c[1]=-np.dot(c,a**4-V**4)/(a[1]**4-V[1]**4)
assert np.allclose(c,b.c,rtol=0,atol=3e-14)
def spatial(x):
    z=np.zeros((15,15,15),complex)
    z[tuple(k.T)]=x
    return np.fft.ifftn(z,norm='forward').real
def modes(y):return np.fft.fftn(y,norm='forward')[tuple(k.T)]
def real(x):return np.r_[np.sqrt(2.)*x[:61].real,x[61].real,np.sqrt(2.)*x[:61].imag]
def dot(x,y):return np.vdot(x,y).real
def potential(x):return .5*dot(Q*x,x)+np.mean(spatial(x)**4)/24
def G(x):return Q*x+modes(spatial(x)**3)/6
def F(x):return .02*modes(sum(spatial(x*t*3j)**2 for t in k.T))
def passive(x,y):
    f=y-x+h*G(x)
    r=x-y+h*G(y)
    return potential(x)-potential(y)+(dot(f,f)-dot(r,r))/(4*h)
def jac(x,y):
    r=x-y+h*G(y)
    return G(x)-G(y)-Q*r-modes(spatial(y)**2*spatial(r)/2)
def density(x,y,sign):
    z=real(y-(1-h*q)*x)/s
    M=np.column_stack([real(q*x-G(x)),real(F(x))])*h/s
    S=np.eye(123)+(1+np.sqrt(2./np.sum(M*M)))*(M@M.T)
    chol=np.linalg.cholesky(S)
    a=np.linalg.solve(chol,z)
    r=z-M@np.array([1,sign])
    return np.prod(chol.diagonal())*np.exp(.5*(a@a-r@r))
def other(x):return np.roll(x,-1,axis=-1)*np.roll(x,1,axis=-1)
def leg(x,y,sign):
    X=x[tri];Y=y[tri]
    B=sign*F(x)-G(x)
    prop=X+h*B[tri]
    l=passive(x,y)
    accept=np.exp(min(l,0))
    slope=jac(x,y)[tri] if l<0 else 0.*X
    D=(X-a*X)/h+accept*((prop-X)/h+slope)
    # Ordered cross-pairs about the midpoint.
    Z=(prop+Y)/2
    U1=np.roll(Z,-1,axis=-1)*np.roll(slope,1,axis=-1)
    U2=np.roll(Z,1,axis=-1)*np.roll(slope,-1,axis=-1)
    T=(1-V)*other(X)/h+accept*((other(prop)-other(X))/h+U1+U2)
    return D,T,density(x,y,sign)
@lru_cache(None)
def table():return m.mixed.weak.tables()
def trial(x):
    i,j,k,C,lin,z,D,w=table()
    trip=(x[i]*x[j]*x[k]).real
    score=[]
    for t in range(48,64):
        p=63-t
        u=trip@C[:,p]+x[61].real*lin[p]
        r=z[p]
        y=1+u+(u*u-r)/2+(u**3-3*r*u)/6+(u**4-6*r*u*u+3*r*r)/24
        score.append(y+(np.abs(x)**2-1/w)@D[:,p])
    return np.array(score)
def drift(x,y):
    f=F(x);f=f*min(1.,np.sqrt(.55/.016)/np.linalg.norm(f))
    d=y-x+h*G(x)
    return np.exp((dot(d,d)-dot(d-h*f,d-h*f))/(4*h))
def price(z,u,y):
    Z=z[tri]
    W=np.exp(np.dot(real(z),real(z))/2-np.mean(spatial(z)**4)/24)
    same=0.
    for sign in (-1,1):
        d,g,R=leg(z,u,sign)
        w=trial(sign*z)
        for i in range(16):
            j=i%4
            op=c*(a**(3-j)*V**j*other(Z)*d-V**(3-j)*a**j*Z*g)
            val=op.real.sum()/24-sign*.0026
            same+=sign*np.clip(w[i],-8.,8.)*R*val/32
    A=np.exp(min(passive(z,y),0))
    R0=density(z,y,0)
    wa=np.clip(trial(y)*drift(y,z),-8,8)
    wr=np.clip(trial(z)*drift(z,y),-8,8)
    nearest=nohold=wrong=0.
    def J(x,r):
        j=r+1
        X=x[tri]
        M=c*(a**(3-j)*V**r*d*(other(X)-V*other(Z))
            -V**(3-j)*a**r*g*(X-a*Z))
        return R*M.real.sum()/24
    for i in range(16):
        r=i%4
        if r==3:continue
        a0=A*wa[i]*J(y,r)
        b0=(1-A)*wr[i]*J(z,r)
        nearest+=(a0+b0)/16
        nohold+=a0/16
        wrong+=(A*wr[i]*J(y,r)+(1-A)*wa[i]*J(z,r))/16
    return (-W*same,-W*R0*nearest,abs(W*R0*(nearest-nohold)),
            abs(W*R0*(nearest-wrong)),passive(z,y))
def run(block=False):
    m.prepare()
    try:
        rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([m.seed,0])))
        saved=[]
        def observer(x,y):
            saved.append((x,y))
            return m.op(x,y)
        primary,lag,margin,_=m.run(rng,observer,128)
        (_,z),(_,u),(y,_)=saved
        # Cover both passive-ratio signs in an existing frozen static tile.
        a0=np.array([passive(x,t) for x,t in zip(z,y)])
        idx=np.r_[np.flatnonzero(a0<0)[:8],np.flatnonzero(a0>0)[:8]]
        assert len(idx)==16
        t,x,held,order,log=np.array([price(z[i],u[i],y[i]) for i in idx]).T
        errors=(max(abs(t-primary[idx])),max(abs(x-lag[idx])))
        print('max primary / nearest errors',*errors)
        print('maximum changes on dropping rejection / swapping endpoint order',max(held),max(order))
        assert max(errors)<1e-10 and min(max(held),max(order))>1e-9
        if block:
            row,_=m.worker(0)
            ref=json.loads((src/'formal.jsonl').read_text().splitlines()[0])
            assert row==ref
            print('cold full block 0',row['total'],row['sha'])
    finally:
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(m.op.library._handle)
        m.tmp.cleanup()
if __name__=='__main__':
    assert __debug__
    run('--block' in sys.argv[1:])
