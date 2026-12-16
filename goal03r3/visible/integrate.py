"""One fixed product test on auxiliary Gaussian pairs. No dynamics."""
from lift import prepare,root,pair,np
from scipy.special import rel_entr
from concurrent.futures import ThreadPoolExecutor
import sys,time,hashlib

def scalar(a):
    lw,b,e,o,lr,x0,A,B=a.T
    w=np.exp(lw)
    eps=np.exp(-15.)
    normalization=((1-eps)*np.exp(lw-b)+eps*w)*np.cosh(.24*np.clip(x0,-6.,6.))-w
    b=np.clip(b,-1.,24.)
    y=b+.72*(b-.009)**2
    c=e+230*(e-.00055)**2+800*o*o
    p=np.exp(np.minimum(A,0))
    q=np.clip(np.exp(-.003*np.logaddexp(0,-B/.003)),.001,.9999)
    d=rel_entr(p,q)+rel_entr(1-p,1-q)
    v=d-.0002
    m=np.minimum(v,15/280)
    gate=d+140*m*(2*v-m)
    g=np.exp(lw+lr)*gate
    return normalization+w*(y+16*c)+16*g,w,np.column_stack((w,w*b,w*b*b,w*e,w*c,g,normalization))

def run(nproc):
    for row in (root/'freeze.sha256').read_text('ascii').splitlines():
        sha,name=row.split()
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==sha
    seed=int((root/'seed.txt').read_text('ascii').strip(),16)
    cleanup,fn=prepare()
    def block(j):
        rng=np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(j,)))
        a=np.vstack([fn(*pair(rng,256)) for _ in range(16)])
        assert np.isfinite(a).all()
        x,w,z=scalar(a)
        y=np.log1p(np.vstack((-x,w-x))/5300)
        assert abs(y).max()<.25 and np.isfinite(y).all()
        lo=np.floor((y-1.001e-10)*2**48).astype(np.int64).sum(1)
        return lo,np.r_[z.mean(0),x.max()]
    t=time.perf_counter()
    try:
        with ThreadPoolExecutor(nproc) as pool:
            out=[]
            for j,val in enumerate(pool.map(block,range(2048))):
                out.append(val)
                if j%32==31:
                    print(j+1,time.perf_counter()-t,flush=True)
    finally:
        cleanup()
    a,b=map(np.stack,zip(*out))
    path=root/'pairs.npz'
    if path.exists():
        old=np.load(path)
        assert abs(a-old['lo']).max()<4096
        np.testing.assert_allclose(b,old['stats'],atol=1.e-9,rtol=1.e-7)
    else:
        np.savez(path,lo=a,stats=b)
    print('mean stats',b.mean(0),'max X',b[:,-1].max())
    print('log endpoints',a.sum(0)/2**48)

if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 2)
