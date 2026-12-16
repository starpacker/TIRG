"""Fixed independent test of the primary signed price and two temporal residuals."""
from primal import *
from fractions import Fraction as F
from multiprocessing import get_context
from hashlib import sha256
ROOT=Path(tempfile.gettempdir())/'pupil_central_1216'
N=1<<22
block=1<<15
scale=1<<44
seed=61955669348125130997
caps=np.array([80000,240000,40000,120000,12000,36000])
def row(env,rng,m):
    x=draw(rng,m)
    def one0(x):
        d,c,G=env.jet(x)
        return weight(x,d),primary(env,d,c)*1e6,np.abs(d[:,7,0].real)<2e-9
    w,u,k=one0(x)
    x[:,123:]=draw(rng,m)[:,123:]
    _,v,l=one0(x)
    d=weak.density(x[:,:123])
    z=.5*(u+v)
    r=(z[:,2]+(d*z[:,:2]).sum(1)).sum(1)
    y=np.column_stack((measure(u,v)[:,:2]/1.273,r/1.313))*w[:,None]
    err=np.array([.001,.001,.0003])+1e-7*abs(y)
    charge=np.minimum(caps,np.repeat(y+err,2,axis=1))
    charge[k|l]=caps
    stat=np.log1p(-.95*charge/caps)
    assert np.all(np.isfinite(stat)) and np.max(abs(stat))<10
    return y,np.floor((stat-2e-12)*scale).astype(np.int64),k|l
def init():
    global env
    env=Pupil()
def job(j):
    out=ROOT/('centers_%03d.npz'%j)
    if out.exists():
        with np.load(out) as data:assert data['j']==j and data['lo'].shape==caps.shape
        return
    tic=time.perf_counter()
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    y,stat,bad=[np.concatenate(z) for z in zip(*(row(env,rng,128) for _ in range(block//128)))]
    assert len(y)==block
    temp=out.with_suffix('.tmp.npz')
    np.savez_compressed(temp,j=j,lo=stat.sum(0),sha=sha256(stat.tobytes()).hexdigest(),
        mean=y.mean(0),mx=y.max(0),mn=y.min(0),ms=(y*y).mean(0),bad=bad.sum(),hits=(np.repeat(y,2,axis=1)>=caps).sum(0))
    temp.replace(out)
    print(j,round(time.perf_counter()-tic,2),time.strftime('%H:%M:%S'),flush=True)
def collect():
    data={}
    for j in range(N//block):
        with np.load(ROOT/('centers_%03d.npz'%j)) as ar:
            assert ar['j']==j
            for k in ar.files:data.setdefault(k,[]).append(ar[k])
    np.savez_compressed(here/'main.npz',**data)
def bounds(verbose=False):
    with np.load(here/'main.npz') as ar:
        assert np.array_equal(ar['j'],np.arange(N//block))
        total=[sum(map(int,c)) for c in ar['lo'].T]
        if verbose:
            print('means, max, min, guards, hits',ar['mean'].mean(0),ar['mx'].max(0),ar['mn'].min(0),ar['bad'].sum(),ar['hits'].sum(0))
            print('integer lower sums',total)
    ans=[(10-F(t,scale))*int(c)/(F(19,20)*N) for t,c in zip(total,caps)]
    if verbose:print('clipped bounds',list(map(float,ans)))
    return ans
if __name__=='__main__':
    if sys.argv[1]=='pilot':
        init()
        rng=np.random.default_rng(7245517)
        start=time.perf_counter()
        y,s,k=[np.concatenate(z) for z in zip(*(row(env,rng,128) for _ in range(24)))]
        print('ms',1e3*(time.perf_counter()-start)/len(y),'mean',y.mean(0),'guards',k.sum())
        print((10/N-s.mean(0)/scale)*caps/.95)
    if sys.argv[1]=='formal':
        ROOT.mkdir(exist_ok=True)
        with get_context('spawn').Pool(int(sys.argv[2]),initializer=init) as pool:
            list(pool.imap_unordered(job,range(N//block)))
        collect()
    if sys.argv[1]!='pilot':bounds(True)
