"""Independent static integral of three diagonal time quadratic forms; no films."""
import os,sys,hashlib,time,tempfile
from pathlib import Path
from multiprocessing import get_context
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'weakdual'))
import center as C
import numpy as np
seed=710200869451000187903404613
blocks=128
n=65536
scale=2**46
targets=(0,1,8)
def verify():
    import receipt
    receipt.sources()
    for row in (here/'freeze.sha256').read_text().splitlines():
        sig,path=row.split()
        assert hashlib.sha256((here/path).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==sig,path
    assert C.rho==C.F('.98') and C.den==1.273 and C.Cexact==(C.F('.0075'),C.F('.0025'))
def compute(j):
    path=folder/f'block{j:03d}.npz'
    if path.is_file():
        with np.load(path) as z:assert z['j']==j
        return
    tic=time.time()
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    sums=np.zeros((2,3),dtype=np.int64)
    top=np.zeros_like(sums)
    bad=0
    guard=np.inf
    digest=hashlib.sha256()
    for _ in range(n//256):
        X=C.aux(rng,256)/np.sqrt(C.q)
        (u,r,w,g),(v,s,w1,h)=C.auxblocks(X,rng)
        assert np.array_equal(w,w1)
        x=u*v
        a,b=x[:,:,:48].sum(axis=2),x[:,:,48:].sum(axis=2)
        y=(w*r*s)[:,None,None]*(a[:,:,None]+b[:,:,None]*(np.array(targets)/8))/64
        assert np.isfinite(y).all()
        val=y+1.1e-12+np.abs(y)*1.1e-7
        top+=(val>=C.caps[:,None]).sum(0)
        bad+=int((g|h).sum())
        val=np.minimum(val,C.caps[:,None])
        val[g|h]=C.caps[:,None]
        logs=np.log1p(-val*C.lamb[:,None])
        assert abs(logs).max()<10
        lo=np.floor((logs-2e-12)*scale).astype(np.int64)
        guard=min(guard,float(logs.min()))
        digest.update(lo.astype('<i8').tobytes())
        # Use Python integers when accumulating more than one 256-row group.
        if _==0:sums=sums.astype(object)
        sums+=lo.sum(0).astype(object)
    assert max(abs(x) for x in sums.flat)<2**62
    tmp=path.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,j=j,logs=sums.astype(np.int64),caps=top,bad=bad,guard=guard,sha=digest.hexdigest())
    tmp.replace(path)
    print('block',j,round(time.time()-tic,3),time.strftime('%T'),flush=True)
def run(path,p,cold):
    global folder
    folder=path
    path.mkdir(exist_ok=True)
    with get_context('spawn').Pool(p,initializer=start,initargs=(path,)) as pool:
        list(pool.imap_unordered(compute,range(blocks)))
    out={}
    for i in range(blocks):
        with np.load(path/f'block{i:03d}.npz') as z:
            assert z['j']==i
            for k in z.files:out.setdefault(k,[]).append(z[k])
    file=here/'forms.npz'
    if cold or file.exists():
        with np.load(file) as a:
            assert set(a.files)==set(out)
            assert all(np.array_equal(a[k],out[k]) for k in a.files)
        print('all archived fields matched in an independent directory',flush=True)
    else:
        tmp=file.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**out)
        tmp.replace(file)
    receipt()
def start(path):
    global folder
    folder=path
    C.initmain()
def receipt():
    from fractions import Fraction as F
    from mpmath import iv
    verify()
    with np.load(here/'forms.npz') as z:
        assert np.array_equal(z['j'],np.arange(blocks))
        assert len(set(z['sha']))==blocks and all(len(x)==64 for x in z['sha'])
        assert z['guard'].min()>-10
        print('clipping, guards',z['caps'].sum(0),z['bad'].sum())
        s=z['logs']
        assert s.shape==(blocks,2,3) and s.dtype==np.int64
        out={}
        for j,k in enumerate(targets):
            d=[]
            for i,c in enumerate(C.Cexact):
                log=sum(map(int,s[:,i,j]))
                upper=(F(19,2)-F(log,scale))*c/(blocks*n*C.rho)
                d.append(upper)
                print('time weights, sector, sum, main upper',F(k,8),i,log,float(upper))
            out[F(k,8)]=d
        assert 6*iv.exp(-iv.mpf('9.5'))<iv.mpf('.000450')
        return out
if __name__=='__main__':
    assert __debug__
    verify()
    if len(sys.argv)==1:receipt()
    else:
        mode,p=sys.argv[1:]
        assert mode in ('formal','cold')
        run(Path(tempfile.gettempdir())/('tirg_timeform_03_'+mode),int(p),mode=='cold')
