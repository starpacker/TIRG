"""Conditional Jensen reduction of the cost at a hidden rejection."""
from testing import *
from concurrent.futures import ThreadPoolExecutor
seed=72044181745906383822918552159
count=128
def aligned(rng,x,fn,m):
    n=len(x)
    fields=fn[1](x)
    M,N=fields[:,:,2:125],fields[:,:,125:]
    Nc=N/np.maximum(1.,np.sqrt(np.sum(N*N,axis=-1)/.00025)/10.)[:,:,None]
    b,s=basis(M-Nc,Nc)
    z=rng.normal(size=(n,m,123))
    z-=z@b.transpose(0,2,1)@b
    z=fourier(rng.normal(size=(n,1,7))@b+np.concatenate([z,-z],1))
    a=fn[2](x,z)
    return a.transpose(2,0,1),s,np.sum(np.any(np.sum(N*N,axis=-1)>.025,axis=0))

def part(j,fn):
    tic=time.thread_time()
    rng=np.random.default_rng(np.random.SeedSequence([seed,j]))
    u=[];low=np.inf;clipped=0
    for i in range(8):
        x=fourier(rng.standard_normal((128,123)))/np.sqrt(K+1.6)
        (lw,A,B,C),s,hit=aligned(rng,x,fn,24)
        clipped+=int(hit)
        r=-np.expm1(np.minimum(0.,A))
        q=1-np.clip(np.exp(-.0025*np.logaddexp(0.,-(B+C)/.005)),.1,.999935)
        v=np.clip(ether.trials(x)[0].mean(1),0.,9.)
        gap=rel_entr(r,q).mean(1)-rel_entr(r.mean(1),q.mean(1))
        u.append(16*np.exp(lw[:,0])*v*gap)
        low=min(low,s)
    x=np.concatenate(u)
    # Log test on Y with lambda=3. Positive statistic, no upper-tail allowance needed.
    y=reduce(3*x,None,True)
    return dict(j=j,clipped=clipped,total=sum(map(int,y)),sha256=hashlib.sha256(y.tobytes()).hexdigest(),
                mean=float(x.mean()),maximum=float(x.max()),low=float(low),thread_cpu=time.thread_time()-tic)
def main(mode,threads):
    if mode=='check':return run('aligned',None,count,mode,None,8)
    fn=prepare()
    try:
        with ThreadPoolExecutor(threads) as pool:
            d=Path(tempfile.gettempdir())/'tirg_gauge_frozen'/'aligned'
            jobs={j:pool.submit(part,j,fn) for j in range(count)
                  if not(mode=='formal' and (d/('%05d.json'%j)).is_file())}
            return run('aligned',lambda j,f:f[j].result(),count,mode,jobs,4)
    finally:fn[0]()
if __name__=='__main__':
    main(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 4)
