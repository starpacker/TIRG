"""One fixed profile of the prepared-field trial under the passive Gibbs law."""
import os,sys,hashlib,time,tempfile
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'visible/ashen'))
import gear
from gear import np
folder=Path(tempfile.gettempdir())/'tirg_relief_1218'
seed=5077431450911031008112272009
thresholds=np.r_[np.arange(50,351),np.arange(360,1001,10)]
assert len(thresholds)==366
block=1<<16
batch=512
scale=1<<34
def frozen():
    for line in (here/'freeze.sha256').read_text().splitlines():
        sig,path=line.split()
        assert hashlib.sha256((here/path).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==sig,path

def trial(x,fn):
    W,P,_,_,u,d,_,_,z,_=fn(x)
    w=1+u+(u**2-z)/2+(u**3-3*z*u)/6+(u**4-6*z*u**2+3*z*z)/24+d
    return W*np.exp(-.2*P),w

def field(rng,m):
    z=rng.normal(size=(m,123))
    x=np.column_stack((z[:,:61]+1j*z[:,62:],z[:,61]*np.sqrt(2),z[:,:61][:,::-1]-1j*z[:,62:][:,::-1]))
    return x/np.sqrt(2*(gear.force.K+1.6))

def part(j,fn,pilot=False):
    path=folder/f'part_{j:03}.npz'
    if not pilot and path.exists():
        with np.load(path) as data:assert data['j']==j and data['hist'].shape==(367,)
        return
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([370431 if pilot else seed,j])))
    start=time.perf_counter()
    W,w=[np.concatenate(r) for r in zip(*(trial(field(rng,batch),fn) for _ in range(block//batch)))]
    assert np.isfinite(W).all() and np.isfinite(w).all() and W.min()>=0 and W.max()<1.72
    index=np.searchsorted(thresholds,100*(w+1e-8+1e-8*abs(w)),side='right')
    y=np.ceil((W+1e-8)*scale).astype(np.int64)
    hist=np.zeros(367,dtype=np.int64)
    np.add.at(hist,index,y)
    assert hist.sum()==y.sum() and y.max()<2*scale
    data=dict(j=j,hist=hist,sha=hashlib.sha256(np.column_stack((index,y)).astype('<i8').tobytes()).hexdigest(),
              mx=w.max(),stats=np.array([W.mean(),(W*w).mean(),(W*w*w).mean()]))
    if pilot:print('diagnostic only',data['stats'],data['mx'],hist.cumsum()[-1]/(scale*block))
    else:
        tmp=path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**data)
        tmp.replace(path)
    print(j,round(time.perf_counter()-start,3),time.strftime('%H:%M:%S'),flush=True)
def merge():
    d={}
    for j in range(256):
        with np.load(folder/f'part_{j:03}.npz') as f:
            assert f['j']==j
            for key in f.files:d.setdefault(key,[]).append(f[key])
    p=here/'law.npz'
    if p.exists():
        with np.load(p) as f:assert all(np.array_equal(f[k],v) for k,v in d.items())
    else:np.savez_compressed(p,**d)
if __name__=='__main__':
    op=sys.argv[1]
    if op!='pilot':frozen()
    m,fn=gear.prepare()
    if op=='pilot':
        x=field(np.random.default_rng(8068),128)
        W,w=trial(x,fn)
        u=gear.weak.density(x)
        d=np.max(abs(w-(1+u[:,:,15].sum(1))))
        assert d<1e-11
        print('trial agreement',d)
        part(0,fn,True)
    elif op=='formal':
        folder.mkdir(exist_ok=True)
        for j in range(256):part(j,fn)
        merge()
    else:raise ValueError(op)
