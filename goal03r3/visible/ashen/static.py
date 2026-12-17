"""One scalar nuisance supremum per passive Gaussian center. No dynamics."""
from gear import *
from hashlib import sha256
from fractions import Fraction as F
from functools import lru_cache
root=Path(tempfile.gettempdir())/'tirg_ashen_1218'
seed=912673375051917886023
params=((1.39,1.07,1.60),(1.45,1.15,1.64),(1.6,1.37,1.74),(1.50,1.29,1.68))
# Full formal counts, microsteps only enter via fixed zero-mode shift.
N=1<<24
chunk=1<<16
batch=512
cap=62
scale=1<<44
beta=.007
zeta=.034
rc=.58
K=27
def fx(t):
    D=t*t/(1-.4*t*t)
    return beta*D+zeta*D*D
@lru_cache(None)
def intervals(L,T):
    lam=1/np.expm1(L)
    aa=1+lam
    b=lam*np.cosh(T)
    w=np.sqrt(1+2*lam+b*b)-b
    x=np.linspace(0,rc,291)
    lo=x[:-1]
    hi=x[1:]
    d=((-w*np.sqrt(lo)+np.sqrt(w*w*lo+4*lam*aa))/(2*lam))**2
    assert min(d-hi)>0
    hi1=-np.log(np.maximum(1e-200,lo))+hi-1
    hi1[0]=np.inf
    hi2=-np.log(d)+2*np.log(aa/(lam+w*np.sqrt(lo/d)))+(d-lo)*lam/aa+hi-1
    return hi,np.minimum(hi1,hi2)+fx(1)
def individual(data,tau,L,T):
    W,A,m,v,o=data
    # For all e, C(e)<=e+L. Eliminate e by completing the square.
    h=tau/A
    remote=L+fx(1)+abs(v)+.25/h
    hi,t=intervals(L,T)
    small=np.max(t[None,:]-h[:,None]*np.maximum(v[:,None]-hi[None,:],0)**2,axis=1)
    # e>=.58.  Complete squares jointly on e-v and e(t-o/v).
    a=(rc-1-np.log(rc))/(rc-1)**2
    x=np.clip(o/np.maximum(v,.001),-.99,.99)
    f=fx(x)
    fp=(beta+2*zeta*x*x/(1-.4*x*x))*2*abs(x)/(1-.4*x*x)**2
    hh=(fx(1)-f-fp*(1-abs(x)))/(1-abs(x))**2
    k=h/np.maximum(1e-8,1-m*m)
    s=h-a+k*(x-m)**2
    c=abs(k*(x-m))
    d=k-hh/rc**2
    det=s*d-c*c
    p1=a*abs(v-1)
    p2=fp/(2*rc)
    pay=a*(v-1)**2+f+(d*p1*p1+2*c*p1*p2+s*p2*p2)/np.maximum(det,1e-5)
    ok=(s>.0001)&(d>.0001)&(det>.0001)&(v>.01)&(abs(x)<.98)&(abs(m)<.98)
    other=np.where(h>a+.001,a*(v-1)**2*h/np.maximum(h-a,1e-4)+fx(1),remote)
    mid=np.where(ok,np.minimum(pay,other),other)
    val=W*np.minimum(remote,np.maximum(small,mid))
    assert np.min(val)>=0 and np.isfinite(val).all()
    return val
def compute(fn,rng):
    q=field(rng,batch)
    dat=pair(fn(q),K)
    return np.stack([individual(dat,*p) for p in params],1)
def part(j,fn,formal):
    path=root/f'part_{j:03}.npz'
    if formal and path.exists():
        with np.load(path) as ar:assert ar['j']==j and ar['lower'].shape==(4,)
        return
    tic=time.perf_counter()
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed if formal else 572512,j])))
    y=np.concatenate([compute(fn,rng) for _ in range(chunk//batch)])
    v=np.minimum(cap,y*(1+1e-6)+1e-8)
    z=np.log1p(-.95*v/cap)
    assert abs(z).max()<4
    lower=np.floor((z-2e-12)*scale).astype(np.int64)
    # Half-block sums cannot overflow. Python addition checks their combined range.
    p,q=np.split(lower,2)
    total=[sum(map(int,t)) for t in zip(p.sum(0),q.sum(0))]
    assert max(map(abs,total))<2**63
    data=dict(j=j,lower=total,mean=y.mean(0),second=(y*y).mean(0),mx=y.max(0),
              hits=(v>=cap).sum(0),sha=sha256(lower.tobytes()).hexdigest())
    if formal:
        tmp=path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**data)
        tmp.replace(path)
    else:print('pilot only',data)
    print('block',j,'sec',round(time.perf_counter()-tic,3),time.strftime('%H:%M:%S'),flush=True)
def merge():
    d={}
    for j in range(N//chunk):
        with np.load(root/f'part_{j:03}.npz') as ar:
            assert ar['j']==j
            for k in ar.files:d.setdefault(k,[]).append(ar[k])
    np.savez_compressed(here/'prior.npz',**d)
def bounds():
    with np.load(here/'prior.npz') as ar:
        assert np.array_equal(ar['j'],np.arange(N//chunk))
        assert len(set(ar['sha']))==N//chunk and all(len(s)==64 for s in ar['sha'])
        sums=[sum(map(int,t)) for t in ar['lower'].T]
        print('sums',sums)
        print('means max hits',ar['mean'].mean(0),ar['mx'].max(0),ar['hits'].sum(0))
    upper=[(F('9.22')-F(s,scale))*cap/F('.95')/N/F('1.273')+F('2.559')**10*9**9/(10**10*8**9) for s in sums]
    print('passive static upper',list(map(float,upper)))
    return upper
if __name__=='__main__':
    mode=sys.argv[1]
    if mode in ('pilot','formal'):
        m,fn=prepare()
        if mode=='pilot':part(0,fn,False)
        else:
            root.mkdir(exist_ok=True)
            for j in range(N//chunk):part(j,fn,True)
            merge()
    if mode=='merge':merge()
    if mode!='pilot':bounds()
