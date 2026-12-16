"""Tail diagnostics for a tilted reference. No confidence, no certificate."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cost import *
Q=K+2.
alpha0=8.
def draw(rng,m):
    z,g=sample(rng,m,True)
    for a0 in (z,g):
        a0[:,:123]*=np.sqrt(q/Q)
        a0[:,246:]*=np.sqrt(alpha0/16.)
    return z,g
def gen(env,x,v):
    co,wt,slope,ell=field(env,x,v)
    _,_,_,G,_,_,_=env.base(x[:,:123],x[:,:123])
    slope=np.sqrt(norm((Q*x[:,:123]-G)/np.sqrt(Q)))
    wt=co[:,1,0]*.5-co[:,0,0]
    return co,wt,slope,ell
def one(n,j):
    env=Engine()
    env.meta,env.base=force.prepare()
    rng=np.random.default_rng(914864+10*j)
    t=time.perf_counter()
    raw=[np.concatenate(z) for z in zip(*(gen(env,*draw(rng,32)) for _ in range(n)))]
    out=Path(__import__('tempfile').gettempdir())/('lens_focus_%02d.npz'%j)
    np.savez_compressed(out,**dict(zip(('co','wt','slope','ell'),raw)))
    print(j,n*32,time.perf_counter()-t,flush=True)
def read(js):
    return [np.concatenate(z) for z in zip(*(list(np.load(Path(__import__('tempfile').gettempdir())/('lens_focus_%02d.npz'%j)).values()) for j in js))]
if __name__=='__main__':
    from multiprocessing import get_context
    with get_context('spawn').Pool(4) as p:p.starmap(one,[(int(sys.argv[1]),j) for j in range(int(sys.argv[2]))])
