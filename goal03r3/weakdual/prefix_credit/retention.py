"""Single positive lower event for the information discarded after the prefixes."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import sys,time,tempfile
from hashlib import sha256
from fractions import Fraction as F
import numpy as np
here=Path(__file__).resolve().parent
seed=43098719053500625920452763
N=2**18
n=4096
blocks=N//n
batch=128
scale=2**44
archive=here/'statistic.npz'
cache=Path(tempfile.gettempdir())/'tirg_sign_prefix_01'
def verify():
    for line in (here/'freeze.sha256').read_text().splitlines():
        wanted,name=line.split()
        assert sha256((here/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==wanted,name
    from mpmath import iv
    iv.dps=42
    R=iv.mpf
    assert R('.49975')*iv.exp(-R('.0075')*15)>R('.446')
    assert iv.exp(R('.9')/32)<R('1.02853')
    assert iv.exp(-11)<R('.000016702')
def block(j,fn):
    from current import test,gain
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    W,w,p=[np.concatenate(q) for q in zip(*(test(rng,batch,fn) for _ in range(n//batch)))]
    x=gain(W,w,p)
    assert len(x)==n and np.isfinite(x).all() and np.min(x)>=0
    low=np.maximum(0,x*(1-1e-6)-2e-8)
    log=np.log1p(24*low)-2e-12
    assert np.max(abs(log))<8
    code=np.floor(log*scale).astype(np.int64)
    assert n*9*scale<2**63
    return dict(j=j,lo=code.sum(),sha=sha256(code.tobytes()).hexdigest(),
        mean=x.mean(),ms=(x@x)/n,high=x.max(),parts=np.mean(W[:,None]*np.sum(w[:,:,None]*p,axis=1),axis=0))
def credit(verbose=True):
    verify()
    with np.load(archive) as z:
        assert np.array_equal(z['j'],np.arange(blocks))
        assert len(set(z['sha']))==blocks and all(len(str(a))==64 for a in z['sha'])
        assert z['lo'].dtype==np.int64 and np.max(abs(z['lo']))<9*scale*n
        s=sum(map(int,z['lo']))
        if verbose:
            print('log units on 2^-44 grid and digest',s,sha256(''.join(z['sha']).encode()).hexdigest())
            print('diagnostic mean, RMS, high, raw parts',z['mean'].mean(),np.sqrt(z['ms'].mean()),
                z['high'].max(),z['parts'].mean(0))
    out=max(F(0),F(s,scale)-11)/(24*N*F('.636055'))
    if verbose:print('static credit before density error',float(out))
    return out

def price(even,odd,verbose=True):
    """Signed NONPOSITIVE increment to joint before the Ising correction.
    Inputs must be ordinary 64-step unweighted T4, even then odd, absolute.
    """
    x=credit(verbose)
    E=64*((F(even)+F('.000005126'))**2+(F(odd)+F('.000006847'))**2)
    seq=[F(0)]
    for _ in range(63):seq.append(E+F('1.02853')*seq[-1])
    loss=sum(seq[48:])/2000
    if verbose:print('last squared, density charge, signed adjustment',*[float(i) for i in (seq[-1],loss,min(F(0),loss-x))])
    return min(F(0),loss-x)

def run(cold):
    from current import prepare
    verify()
    if not cold:cache.mkdir(exist_ok=True)
    cleanup,fn,_=prepare()
    rows=[]
    try:
        for j in range(blocks):
            if cold:rows.append(block(j,fn))
            else:
                path=cache/('block_%03d.npz'%j)
                if not path.exists():
                    tmp=path.with_suffix('.tmp.npz')
                    np.savez_compressed(tmp,**block(j,fn))
                    tmp.replace(path)
                with np.load(path) as z:rows.append(dict(z))
            assert rows[-1]['j']==j
            print('cold' if cold else 'formal',j,time.strftime('%H:%M:%S'),flush=True)
    finally:cleanup()
    data={k:np.array([r[k] for r in rows]) for k in rows[0]}
    if cold or archive.exists():
        with np.load(archive) as old:
            assert set(data)==set(old.files)
            for k,v in data.items():assert np.array_equal(v,old[k]),k
        print('all aggregate fields and block digests reproduced',flush=True)
    else:
        tmp=archive.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**data)
        tmp.replace(archive)
    credit()
if __name__=='__main__':
    if len(sys.argv)==1:credit()
    elif len(sys.argv)==3:price(*map(F,sys.argv[1:]))
    else:
        assert sys.argv[1:] in (['formal'],['cold'])
        run(sys.argv[1]=='cold')

