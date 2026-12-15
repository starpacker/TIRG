"""Fresh single-field auxiliary Gaussian integration, no transitions."""
import sys
from pathlib import Path
src=Path(__file__).resolve().parents[1]/'goal03r21'
sys.path.insert(0,str(src))
import combine as cm
import priceshift as ps
from scipy.linalg import solve
import time,hashlib,sys
from pathlib import Path
from price import np,di,hs,gsample,low,q,k
import force,tensors,os
home=Path(__file__).resolve().parent
def op(M):
    return np.sqrt(-low(-M.conj().T@M))
def setup():
    maps=di.fast_noise()
    force.op=op
    growth=force.setup(maps)
    high=tensors.prepare()
    f5,f4=tensors.rates()
    assert f5<.0000273
    def node(x):
        N,R=maps(x)
        A,C=growth(x,N,R)
        J,g,H=hs.evaluate(x)
        z=ps.metrics(x).ravel()
        d=g-.05*R/np.sqrt(q)
        G3,_=high(x)
        G4=f4(x)
        M=di.mat(x)*hs.scale
        T=di.base(x)*hs.scale
        return np.r_[np.linalg.norm(g-.05*R/np.sqrt(q)),np.linalg.norm(g),-low(H)/2,low(-H),G3,G4,op(N),A,C,low(M),low(M+np.diag(.8/q)),low(T+np.diag(1./q)),z,np.linalg.norm(x)]
    return node
def init():
    global evaluate
    evaluate=setup()
def part(task):
    j,dst,seed=task
    path=dst/f'{j:04}.npy'
    if not path.exists():
        rng=np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(j,)))
        y=np.stack([evaluate(gsample(rng)) for _ in range(512)])
        assert np.isfinite(y).all() and y.shape==(512,29)
        tmp=path.with_suffix('.tmp.npy')
        np.save(tmp,y)
        tmp.replace(path)
    return j
def validate():
    import evaluate
    evaluate.validate()
    for row in (home/'freeze.sha256').read_text().splitlines():
        sha,name=row.split()
        assert hashlib.sha256((home/name).read_bytes()).hexdigest()==sha
def run(nproc):
    from multiprocessing import Pool
    validate()
    seed=int((home/'seed.txt').read_text('ascii').strip(),16)
    dst=Path(os.getenv('TEMP','/tmp'))/('tirg22_'+str(seed)[:18])
    dst.mkdir(exist_ok=True)
    now=time.perf_counter()
    with Pool(nproc,initializer=init) as pool:
        tasks=[(i,dst,seed) for i in range(352)]
        for i,j in enumerate(pool.imap_unordered(part,tasks)):
            if i%5==4:print(i+1,'elapsed',time.perf_counter()-now,flush=True)
    y=np.vstack([np.load(dst/f'{i:04}.npy') for i,_,_ in tasks])
    path=home/'static.npy'
    if path.exists():np.testing.assert_allclose(y,np.load(path),atol=1.e-10,rtol=1.e-8)
    else:np.save(path,y)
    print('mean',y.mean(0),'total',time.perf_counter()-now)
def test():
    node=setup()
    start=time.perf_counter()
    rng=np.random.default_rng(13015)
    y=np.stack([node(gsample(rng)) for _ in range(100)])
    print('pilot mean/max/time',y.mean(0),y.max(0),(time.perf_counter()-start)/len(y))
if __name__=='__main__':
    if '--test' in sys.argv:test()
    else:run(int(sys.argv[1]) if len(sys.argv)>1 else 8)
