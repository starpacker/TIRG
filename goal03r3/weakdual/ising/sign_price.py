"""Static perturbation certifying a charge for correlated hidden signs."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import sys,tempfile,time,atexit
from hashlib import sha256
from fractions import Fraction as F
from multiprocessing import get_context
import numpy as np
here=Path(__file__).resolve().parent
seed=959242371508826650289443212
N=2**22
n=16384
blocks=N//n
batch=256
scale=2**44
archive=here/'statistic.npz'
temp=Path(tempfile.gettempdir())/'tirg_sign_correlation_01'
shrink=F('.015')

def verify():
    for f in (here/'freeze.sha256',here.parent/'conjugate/freeze.sha256',here.parent/'channel/freeze.sha256'):
        for line in f.read_text().splitlines():
            v,b=line.split()
            assert sha256((f.parent/b).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==v,b
    from mpmath import iv
    iv.dps=42
    R=iv.mpf
    d=R('.015');a=d/(1+d)
    phi=iv.sqrt(R(33))*R('.065')
    pen=(1+d)*R('.065')**2/4
    assert phi+pen<R('.375')
    assert iv.log(20*R(4))+R('26.5')+R('.375')-R('4.6')*(20-12)<0
    assert R('1.72')*20*(phi+pen)+R('1.1')*6*a<R('13.1')
    assert R('1.72')*R('1.014272')*R('4.6')*(R(128)/2**25)**2<R('2e-10')

def start():
    global fn
    from kernel import compile_kernel
    cleanup,fn=compile_kernel()
    atexit.register(cleanup)

def value(j):
    from kernel import hidden,score
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    data=np.vstack([score(hidden.node(rng,batch),fn) for _ in range(n//batch)])
    assert data.shape==(n,3) and np.isfinite(data).all()
    raw=-data.sum(1)
    upper=raw+4e-8+2e-6*np.sum(abs(data),1)
    assert upper.max()<13.1
    log=np.log1p(-.075*upper)-2e-12
    assert np.max(abs(log))<8
    code=np.floor(log*scale).astype(np.int64)
    assert n*9*scale<2**63
    return dict(j=j,lo=code.sum(),sha=sha256(code.tobytes()).hexdigest(),
                mean=data.mean(0),ms=raw@raw/n,low=raw.min(),high=raw.max())
def save(j):
    path=temp/('block_%03d.npz'%j)
    if not path.exists():
        tmp=path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**value(j))
        tmp.replace(path)
    with np.load(path) as z:
        assert z['j']==j
        return dict(z)
def check(verbose=True):
    """Signed static correction. Return (old_joint + check())/(1−shrink)
    before dividing by 12, then charge TV separately.
    """
    verify()
    with np.load(archive) as z:
        assert np.array_equal(z['j'],np.arange(blocks))
        assert len(set(z['sha']))==blocks and all(len(str(s))==64 for s in z['sha'])
        assert z['lo'].dtype==np.int64 and np.max(abs(z['lo']))<9*n*scale
        a=sum(map(int,z['lo']))
        if verbose:
            print('lower log units on 2^-44 grid and digest',a,sha256(''.join(z['sha']).encode('ascii')).hexdigest())
            print('diagnostic credits, signed RMS, min, max',z['mean'].mean(0),np.sqrt(z['ms'].mean()),
                  z['low'].min(),z['high'].max())
    raw=(11-F(a,scale))/(F('.075')*N)
    out=raw/(F('.636055') if raw<0 else F('.61713520'))
    if verbose:print('raw, normalized correction, shrink',float(raw),float(out),float(shrink))
    return out
def run(cold,workers):
    verify()
    if not cold:temp.mkdir(exist_ok=True)
    with get_context('spawn').Pool(workers,initializer=start) as pool:
        rows=[]
        for j,row in enumerate(pool.imap(value if cold else save,range(blocks))):
            assert row['j']==j
            rows.append(row)
            print('cold' if cold else 'formal',j,time.strftime('%H:%M:%S'),flush=True)
        pool.close()
        pool.join()
    data={k:np.asarray([r[k] for r in rows]) for k in rows[0]}
    if cold or archive.exists():
        with np.load(archive) as z:
            assert set(data)==set(z.files)
            for k,v in data.items():assert np.array_equal(v,z[k]),k
        print('all aggregate fields and block digests reproduced',flush=True)
    else:
        tmp=archive.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**data)
        tmp.replace(archive)
    check()

if __name__=='__main__':
    if len(sys.argv)==1:check()
    else:
        assert sys.argv[1] in ('formal','cold')
        run(sys.argv[1]=='cold',int(sys.argv[2]))

