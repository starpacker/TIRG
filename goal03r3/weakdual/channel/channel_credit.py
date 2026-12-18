"""Fixed upper event on the static conditional entropy variation."""
from pathlib import Path
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import sys,time,tempfile
from fractions import Fraction as F
from hashlib import sha256
import numpy as np
here=Path(__file__).resolve().parent
seed=481957931065995224759173743
N=2**22
n=16384
batch=256
scale=2**44
blocks=N//n
work=Path(tempfile.gettempdir())/'tirg_binary_channel_01'
archive=here/'statistic.npz'
def verify():
    for line in (here/'freeze.sha256').read_text().splitlines():
        wanted,name=line.split()
        assert sha256((here/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==wanted,name

def block(j,fn):
    from fast import draw
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    terms=np.vstack([draw(rng,batch,fn) for _ in range(n//batch)])
    assert terms.shape==(n,4) and np.isfinite(terms).all()
    raw=terms.sum(1)
    upper=raw+2e-8+1e-6*np.sum(abs(terms),1)
    assert upper.max()<105
    log=np.log1p(-.0095*upper)-2e-12
    assert np.max(abs(log))<8
    code=np.floor(log*scale).astype(np.int64)
    assert np.max(abs(code))<9*scale and n*9*scale<2**63
    return dict(j=j,lo=code.sum(),sha=sha256(code.tobytes()).hexdigest(),
        mean=terms.mean(0),ms=raw@raw/n,low=raw.min(),high=raw.max())

def check(verbose=True):
    verify()
    with np.load(archive) as data:
        assert np.array_equal(data['j'],np.arange(blocks))
        assert len(set(data['sha']))==blocks and all(len(str(x))==64 for x in data['sha'])
        assert data['lo'].dtype==np.int64 and np.max(abs(data['lo']))<9*scale*n
        z=sum(map(int,data['lo']))
        if verbose:
            print('lower log units on 2^-44 grid and digest',z,sha256(''.join(data['sha']).encode('ascii')).hexdigest())
            print('diagnostic terms, RMS, low, high',data['mean'].mean(0),np.sqrt(data['ms'].mean()),
                  data['low'].min(),data['high'].max())
    raw=(10-F(z,scale))/(F('.0095')*N)
    result=raw/(F('.636055') if raw<0 else F('.61667'))
    if verbose:print('static increment raw, normalized',float(raw),float(result))
    return result

def adjustment(raw_profile):
    """Add once to start + atom_credit + storage(extra=4/16).
    Replaces both older T corrections. Input is the unprojected original D0.
    """
    from mpmath import iv
    assert iv.exp(-10)<iv.mpf('.0000454')
    assert raw_profile>0
    v=check()
    out=(iv.mpf(v.numerator)/v.denominator + iv.mpf('.014272')*raw_profile).b
    print('conditional channel adjustment',out)
    return out

def run(cold):
    from fast import prepare
    verify()
    if not cold:work.mkdir(exist_ok=True)
    clean,fn=prepare()
    rows=[]
    try:
        for j in range(blocks):
            if cold:rows.append(block(j,fn))
            else:
                path=work/('block_%03d.npz'%j)
                if not path.exists():
                    tmp=path.with_suffix('.tmp.npz')
                    np.savez_compressed(tmp,**block(j,fn))
                    tmp.replace(path)
                with np.load(path) as z:rows.append(dict(z))
            assert rows[-1]['j']==j
            print('cold' if cold else 'formal',j,time.strftime('%H:%M:%S'),flush=True)
    finally:clean()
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
    check()
if __name__=='__main__':
    if len(sys.argv)==1:check()
    else:
        assert sys.argv[1:] in (['formal'],['cold'])
        run(sys.argv[1]=='cold')
