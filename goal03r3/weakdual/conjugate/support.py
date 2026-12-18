"""Fixed one-sided event for a shared initial-density entropy majorant."""
from pathlib import Path
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import sys,tempfile,time
from fractions import Fraction as F
from hashlib import sha256
import numpy as np
here=Path(__file__).resolve().parent
seed=273359047017742064963861513
N=2**20
batch=256
n=8192
scale=2**44
blocks=N//n
cache=Path(tempfile.gettempdir())/'tirg_support_01'
archive=here/'statistic.npz'
tau=F('.014272')

def verify():
    for f in (here/'freeze.sha256',here.parent/'channel/freeze.sha256'):
        for line in f.read_text().splitlines():
            wanted,name=line.split()
            assert sha256((f.parent/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==wanted,name
    sys.path.insert(0,str(here))
    import support_bound
    support_bound.verify(False)
def block(j,fn):
    from pilot import assess,trials,hidden
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    diff=np.concatenate([assess(trials(hidden.node(rng,batch),fn),2.3) for _ in range(n//batch)])
    assert len(diff)==n and np.isfinite(diff).all()
    upper=diff+2e-8+abs(diff)*1e-6
    assert upper.max()<3.7
    log=np.log1p(-.265*upper)-2e-12
    assert np.max(abs(log))<8
    encoded=np.floor(log*scale).astype(np.int64)
    assert n*9*scale<2**63
    return dict(j=j,lo=encoded.sum(),sha=sha256(encoded.tobytes()).hexdigest(),mean=diff.mean(),
                ms=diff@diff/n,low=diff.min(),high=diff.max())
def check(verbose=True):
    verify()
    with np.load(archive) as f:
        assert np.array_equal(f['j'],np.arange(blocks))
        assert len(set(f['sha']))==blocks and all(len(str(i))==64 for i in f['sha'])
        assert f['lo'].dtype==np.int64 and np.max(abs(f['lo']))<n*scale*9
        total=sum(map(int,f['lo']))
        if verbose:
            print('lower log units on 2^-44 grid and digest',total,sha256(''.join(f['sha']).encode()).hexdigest())
            print('diagnostic mean, RMS, low, high',f['mean'].mean(),np.sqrt(f['ms'].mean()),f['low'].min(),f['high'].max())
    raw=(12-F(total,scale))/(F('.265')*N)
    answer=raw/(F('.636055') if raw<0 else F('.61713520'))
    if verbose:print('static difference raw, normalized',float(raw),float(answer))
    return answer
def upgrade(even,odd,verbose=True):
    """Return the new density storage and normalized conjugate correction.
    Full joint bound = (1+tau)*profile_static_including_epsilon
        + atom_credit.adjustment() + channel_credit.check() + upgrade(even,odd).
    No other storage, channel or sign terms. Use source_fix.rebase.install first.
    """
    sys.path.insert(0,str(here.parents[1]/'visible/profile'))
    import joint_error as je
    from mpmath import iv
    iv.dps=44
    assert iv.exp(-12)<iv.mpf('.000006145')
    b=check(verbose)
    # storage(P,Q)=s*storage(P/s,Q/s), so reuse the original interval program.
    p0=2+1/(4*F('.13'))
    q0=4/F('1.7')
    s=F('2.3')*(1+tau)/p0
    q=q0*(1+tau)+F(4,16)
    storage=je.storage(even,odd,q/s-q0,verbose)
    out=je.rr(s)*storage+je.rr(b)
    if verbose:print('new P, Q, storage, total including correction',float(s*p0),float(q),(je.rr(s)*storage).b,out.b)
    return out.b
def run(cold):
    from pilot import prepare
    verify()
    if not cold:cache.mkdir(exist_ok=True)
    clean,fn=prepare()
    rows=[]
    try:
        for j in range(blocks):
            if cold:rows.append(block(j,fn))
            else:
                file=cache/('block_%03d.npz'%j)
                if not file.exists():
                    tmp=file.with_suffix('.tmp.npz')
                    np.savez_compressed(tmp,**block(j,fn))
                    tmp.replace(file)
                with np.load(file) as f:rows.append(dict(f))
            assert rows[-1]['j']==j
            print('cold' if cold else 'formal',j,time.strftime('%H:%M:%S'),flush=True)
    finally:clean()
    data={k:np.array([r[k] for r in rows]) for k in rows[0]}
    if cold or archive.exists():
        with np.load(archive) as f:
            assert set(data)==set(f.files)
            for k,v in data.items():assert np.array_equal(v,f[k]),k
        print('all aggregate fields and block digests reproduced',flush=True)
    else:
        tmp=archive.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**data)
        tmp.replace(archive)
    check()
if __name__=='__main__':
    if len(sys.argv)==1:check()
    elif len(sys.argv)==3:
        sys.path.insert(0,str(here.parents[1]/'source_fix'))
        import rebase
        rebase.install()
        upgrade(*map(F,sys.argv[1:]))
        rebase.guard()
    else:
        assert sys.argv[1:] in (['formal'],['cold'])
        run(sys.argv[1]=='cold')

