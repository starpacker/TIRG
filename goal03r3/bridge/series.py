"""Four-copy, single-site Gibbs cubature with preassigned multiplicative tests."""
import batch as b
import numpy as np,hashlib,sys,time
from pathlib import Path
base=Path(__file__).resolve().parent
seed=978025114776881
pages,block,nb=512,128,128
N=pages*block*nb
powers=np.array(([2]*6+[4]*6)*2+[2,4])
types=np.array([0]*12+[1]*12+[2]*2)
grid=np.array([[2.,4.,6.,8.,10.,13.,17.,22.],[.5,1.,2.,3.,4.,5.,7.,10.],[.1,.25,.5,.75,1.,1.25,1.75,2.5]])
caps=np.column_stack((np.array([[.15,.005,.005]]*8),grid[types].T**powers))
lam=.875/caps
lam[:,0]=3;lam[:,1:3]=160
cost=np.r_[np.repeat(11.,3),np.repeat(14.,26)]
def prepare():
    global meta,moment
    meta,fn=b.force.prepare()
    def evaluate(x,y):
        r=fn(x,y)
        if x is not y:margin.append(abs(r[2]).min())
        return r
    moment=evaluate
margin=[]
def work(i):
    filename=base/'parts'/('block%03d.npz'%i)
    if filename.is_file():return i,'retained'
    dig=hashlib.sha256()
    now=time.monotonic()
    rng=np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(i,)))
    margin.clear()
    rows=[];zs=[]
    for _ in range(pages):
        Y,w=b.integrals(moment,rng,block)
        rows.append(Y);zs.append(w)
        dig.update(Y.tobytes());dig.update(w.tobytes())
    X=np.concatenate(rows)
    assert np.isfinite(X).all()
    Z=np.concatenate(zs)
    X[:,0]*=-1
    logs=np.array([np.log1p(-l*np.minimum(X,T)).sum(0) for l,T in zip(lam,caps)])
    fixed=np.floor(logs*2**32).astype(np.int64)
    assert np.max(abs(logs))<2**24
    tmp=filename.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,part=i,sha=dig.hexdigest(),logs=fixed,min_abs_ell=min(margin),
             normalizer=Z.sum(),sums=X.sum(0),squares=(X*X).sum(0),low=X.min(0),high=X.max(0))
    tmp.replace(filename)
    return i,round(time.monotonic()-now,1),min(margin),dig.hexdigest()
def combine():
    logs=0;lowell=100.;Z=0.
    for i in range(nb):
        with np.load(base/'parts'/('block%03d.npz'%i)) as ar:
            assert int(ar['part'])==i
            logs=logs+ar['logs']
            lowell=min(lowell,float(ar['min_abs_ell']))
            Z+=float(ar['normalizer'])
    # assume <=2e-10 per observation in the capped statistic
    return (cost-logs*2.**-32)/(lam*N)+3e-10,lowell,Z/N
if __name__=='__main__':
    if sys.argv[1]=='run':
        from concurrent.futures import ProcessPoolExecutor
        (base/'parts').mkdir(exist_ok=True)
        with ProcessPoolExecutor(max_workers=int(sys.argv[2]),initializer=prepare) as e:
            for row in e.map(work,range(nb)):print(*row,flush=True)
    else:
        u,ell,Z=combine()
        print('min abs log gate, normalizer',ell,Z)
        for i,r in enumerate(u.T):print(i,*('%.9g'%a for a in r))

