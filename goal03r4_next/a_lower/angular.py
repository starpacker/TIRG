"""Virtual retests with a conditional angular order and a different dilation.
Only the previously indexed auxiliary centers in tails_512.npz can lower the censored array.
"""
import os
for x in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[x]='1'
import sys,time,tempfile
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import numpy as np
here=Path(__file__).resolve().parent
r3=here.parents[1]/'goal03r3'
sys.path.insert(0,str(r3/'pupil'))
import retest,tailprice as L
options=[(1,15),(1,16),(1,17),(1,18),(1,19),(2,14),(2,15),(2,16),
         (4,12),(4,13),(4,14),(8,11),(8,12),(16,9),(16,10),(32,7)]
seed=53859500465738929946990273702
cache=Path(tempfile.gettempdir())/'tirg_a_retest_1218b'
def sources():
    top,idx,t,s=L.checked(512)
    valid=(t>0)&(t<=2.4)
    assert len(options)==16
    return top,idx,t,s,valid
def init():
    global env,tiles,T,idx
    import tiles
    T,idx,t,s,valid=sources()
    env=tiles.Pupil()
def one(x,key,at):
    t=tiles.t
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,key])))
    _,g=tiles.draw(rng,64,True)
    data=tiles.coeffs(env,np.tile(x,(64,1)),g)
    ks=at[-1]
    t0=t[ks]
    kappa=np.array([j[1] for j in options])
    levels=np.array([j[0] for j in options])
    unique,back=np.unique(np.stack([np.broadcast_to(t0[:,None],(len(ks),len(options))).ravel(),np.tile(kappa,len(ks))],1),axis=0,return_inverse=True)
    rad=unique[:,0]
    scale=8.*rad/unique[:,1]
    z=tiles.bound(data,scale,rad)
    out=np.sort(z,axis=0)[::-1]
    assert np.all(np.isfinite(z)) and np.all(z>=0)
    guard=np.array([.0001,.0001,.001])[at[1],None]
    dest=out[levels[None,:]-1,at[1][:,None],back.reshape(len(ks),-1)]
    return np.ascontiguousarray(dest*(1+2.e-6)+2*guard)
def work(item):
    start=time.perf_counter()
    cpu=time.process_time()
    b,keys=item
    results=[]
    for j,i,x in retest.grouped(keys):
        assert b==j
        key=j*16384+i
        path=cache/f'{key}.npy'
        if not path.exists():
            at=np.where((idx==key)&(tiles.t>0)&(tiles.t<=2.4))
            z=one(x,key,at)
            tmp=path.with_suffix('.part.npy')
            np.save(tmp,z)
            tmp.replace(path)
        results.append(key)
    assert sorted(keys)==sorted(results)
    return b,len(keys),time.perf_counter()-start,time.process_time()-cpu
def load(existing=True):
    top,idx,t,s,valid=sources()
    levels=np.repeat(top[:,:,:,None],len(options),axis=3)
    digest=sha256()
    keys=np.unique(idx[:,:,valid])
    active=[]
    for i in keys:
        path=cache/f'{i}.npy'
        if not path.exists():
            if existing:continue
            raise FileNotFoundError(path)
        z=np.load(path)
        at=np.where((idx==i)&valid)
        assert z.shape==(len(at[0]),len(options))
        digest.update(z.tobytes())
        active.append(int(i))
        levels[at]=np.minimum(levels[at],z)
    levels=np.maximum(top[0,:,:,None],np.sort(levels,axis=0))
    return dict(levels=levels[-np.array(L.ranks)],keys=np.array(active),sha=digest.hexdigest(),seed=str(seed))
def launch(n):
    top,idx,t,s,valid=sources()
    selected={int(i) for i in idx[-n:,:,valid].ravel()}
    keys=[i for i in sorted(selected) if not (cache/f'{i}.npy').exists()]
    partitions={i//16384:[] for i in keys}
    for i in keys:partitions[i//16384].append(i)
    start=time.perf_counter()
    count=len(selected)-len(keys)
    total=0.
    print('start',n,len(selected),len(keys),time.strftime('%Y-%m-%d %H:%M:%S'),flush=True)
    with ProcessPoolExecutor(max_workers=4,initializer=init) as pool:
        for b,k,wall,cpu in pool.map(work,partitions.items()):
            count+=k;total+=cpu
            print(b,k,count,round(wall,3),round(cpu,3),time.strftime('%H:%M:%S'),flush=True)
    print('end',n,count,time.perf_counter()-start,total,flush=True)
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='merge':
        np.savez_compressed(here/'angular.npz',**load(existing=False))
    else:
        cache.mkdir(exist_ok=True)
        launch(int(sys.argv[1]))
