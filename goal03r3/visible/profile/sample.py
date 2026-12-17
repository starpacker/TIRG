"""Joint one-center certification. Frozen auxiliary quadrature, independent of trajectories."""
from ether import *
import time,hashlib
from fractions import Fraction as F
folder=Path(tempfile.gettempdir())/'tirg_profile_D09'
seed=820322369300751461338951293
count=1<<16
size=512
scale=1<<44
levels=(512,1024)
def verify():
    for line in (root/'freeze.sha256').read_text().splitlines():
        sha,name=line.split()
        assert hashlib.sha256((root/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==sha,name
def evaluate(rng,env):
    x,g=pair(rng,size)
    data,trial=env(x,g)
    price=profile(x,data,trial=trial)
    assert np.isfinite(price).all()
    y=np.maximum(0,price.sum(1)*(1+1e-6)+2e-8)
    q=np.log1p(-.999*np.minimum(y,11600)/11600)
    assert np.isfinite(q).all() and np.max(abs(q))<7
    return np.floor((q-1e-15)*scale).astype(np.int64),price

def part(j,env,formal):
    path=folder/f'part_{j:04}.npz'
    if formal and path.exists():
        with np.load(path) as r:assert r['j']==j and r['means'].shape==(5,)
        return
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed if formal else 81662094,j])))
    t=time.perf_counter()
    n=count if formal else count//2
    data,prices=[np.concatenate(m) for m in zip(*(evaluate(rng,env) for _ in range(n//size)))]
    assert len(data)==n
    total=sum(int(s.sum()) for s in np.split(data,2))
    assert abs(total)<2**63
    result=dict(j=j,means=prices.mean(0),maximum=prices.max(0),lo=total,sha=hashlib.sha256(data.tobytes()).hexdigest())
    if formal:
        tmp=path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**result)
        tmp.replace(path)
    else:print('diagnostic only',result)
    print(j,round(time.perf_counter()-t,3),time.strftime('%H:%M:%S'),flush=True)
def merge(m):
    z={}
    for j in range(m):
        with np.load(folder/f'part_{j:04}.npz') as data:
            assert data['j']==j
            for k in data.files:z.setdefault(k,[]).append(data[k])
    path=root/f'joint_{m}.npz'
    if path.exists():
        with np.load(path) as saved:
            assert all(np.array_equal(saved[k],z[k]) for k in z)
    else:
        tmp=path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**z)
        tmp.replace(path)
def cost(m):
    assert m in levels
    with np.load(root/f'joint_{m}.npz') as data:
        assert np.array_equal(data['j'],np.arange(m))
        assert len(set(data['sha']))==m and all(len(str(a))==64 for a in data['sha'])
        assert data['lo'].dtype==np.int64 and np.max(abs(data['lo']))<2**63-1
        v=sum(map(int,data['lo']))
        print('blocks, sum, diagnostic weighted means',m,v,data['means'].mean(0))
    return (F('9.22')-F(v,scale))*11600/F('.999')/(m*count)
if __name__=='__main__':
    op=sys.argv[1]
    if op!='pilot':verify()
    if op=='price':
        print(min(cost(k) for k in levels))
        sys.exit()
    if 'cpu' in sys.argv:
        cleanup,fn=prepare()
        env=lambda x,g:(fn(x,g),trials(x))
    else:
        from device_profile import Device
        env=Device(size)
    if op=='pilot':part(0,env,False)
    elif op=='formal':
        folder.mkdir(exist_ok=True)
        for j in range(max(levels)):
            part(j,env,True)
            if j+1 in levels:merge(j+1)
    else:raise ValueError(op)
    if 'cpu' in sys.argv:cleanup()
