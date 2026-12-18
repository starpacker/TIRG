"""Certified upper row on each four-orientation orbit. No physical movie sampling."""
from testing import *
from adapt import local
from concurrent.futures import ThreadPoolExecutor
seed=12907383292151729344310818827
count=512
def part(j,fn):
    tic=time.thread_time()
    rng=np.random.default_rng(np.random.SeedSequence([seed,j]))
    u=[]
    for i in range(64):
        x=fourier(rng.standard_normal((256,123)))/np.sqrt(K+1.6)
        t=fn[1](x)
        v,r=trial(x)
        u.append(local(x,t,v,r,.008,.00175,2.2,15.,10.,.4119))
    w=np.vstack(u)
    x=w[:,:3].sum(1)
    # No lower clipping. Arithmetic protection and global upper bound.
    assert np.isfinite(x).all() and np.max(x)<233
    y=np.floor((np.log1p(-(.999/233)*(x+1.e-8))-1.e-14)*2**44).astype('<i8')
    return dict(j=j,total=sum(map(int,y)),sha256=hashlib.sha256(y.tobytes()).hexdigest(),
                mean=w.mean(0).tolist(),maximum=float(x.max()),minimum=float(x.min()),
                thread_cpu=time.thread_time()-tic)
def main(mode,threads):
    if mode=='check':return run('static',None,count,mode,None,8)
    fn=prepare()
    try:
        with ThreadPoolExecutor(threads) as pool:
            d=Path(tempfile.gettempdir())/'tirg_gauge_frozen'/'static'
            jobs={j:pool.submit(part,j,fn) for j in range(count)
                  if not(mode=='formal' and (d/('%05d.json'%j)).is_file())}
            return run('static',lambda j,f:f[j].result(),count,mode,jobs,4)
    finally:fn[0]()
if __name__=='__main__':
    main(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 4)
