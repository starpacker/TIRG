"""Eleven static one-sided tests of the two residual gate channels."""
from bounds import *
from concurrent.futures import ThreadPoolExecutor
import hashlib,json
seed=687056371226071118297642683890129993
count=256
ix=np.r_[0:9,10,12]
lam=np.array([.08,.12,.08,.25]+[.90]*6+[.99])
def block(fn,j):
    tic=time.thread_time()
    rng=np.random.default_rng(np.random.SeedSequence([seed,j]))
    u=[]
    logw=-1.e8
    bad=0
    low=np.full(20,np.inf)
    high=-low.copy()
    for _ in range(16):
        x=rng.standard_normal((4096,123))/np.sqrt(Q+.6)
        r=fn(x)
        assert np.isfinite(r).all()
        a,ok=tests(x,r)
        u.append(a[:,ix])
        low=np.minimum(low,r.min(0));high=np.maximum(high,r.max(0))
        if np.any(~ok):
            bad+=int((~ok).sum())
            logw=max(logw,r[~ok,0].max())
    x=np.vstack(u)
    assert np.isfinite(x).all() and x.min()>=0 and x.max()<=1
    assert len(x)==65536
    y=np.floor((np.log1p(-lam*np.minimum(1,x+1.e-10))-1.e-13)*2**44).astype('<i8')
    assert np.max(abs(y))*float(len(y))<9.e18
    return dict(j=j,total=y.sum(0).tolist(),mean=x.mean(0).tolist(),peak=x.max(0).tolist(),
          bad=bad,logw=float(logw),low=low.tolist(),high=high.tolist(),sha=hashlib.sha256(y.tobytes()).hexdigest(),
          cpu=time.thread_time()-tic)
def main(mode,threads=4):
    assert __debug__ and mode in ('check','formal','cold','first')
    fn,clean=prepare()
    try:
        target=here/'integral.jsonl'
        old=[json.loads(row) for row in target.read_text().splitlines()] if target.exists() else []
        assert [u['j'] for u in old]==list(range(len(old)))
        start=len(old) if mode=='formal' else 0
        stop=count
        if mode in ('cold','first'):assert len(old)==count
        if mode=='first':stop=1
        if mode=='check':
            print(block(fn,88101))
            return
        t=time.perf_counter()
        with ThreadPoolExecutor(threads) as pool:
            jobs=[pool.submit(block,fn,j) for j in range(start,stop)]
            for j,task in enumerate(jobs,start):
                rec=task.result()
                if mode=='formal':
                    with target.open('ab') as stream:stream.write((json.dumps(rec,separators=(',',':'))+'\n').encode())
                else:
                    assert all(rec[a]==old[j][a] for a in ['sha','j','total','bad'])
                if j%4==0 or j==count-1:print(mode,j,rec['bad'],rec['sha'][:18],round(time.perf_counter()-t,3),flush=True)
    finally:clean()
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 4)
