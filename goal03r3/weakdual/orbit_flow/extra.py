"""One frozen static scalar, independently seeded white centers."""
import orthogonal as h
from hidden import np,here,node
from hashlib import sha256
from fractions import Fraction as F
from pathlib import Path
import tempfile,sys,time
seed=452867551692786425910312
N=2**21
n=16384
scale=2**44
blocks=N//n
base=Path(tempfile.gettempdir())/'tirg_orbit_flow_02'
archive=here/'second.npz'
def verify():
    for line in (here/'second.sha256').read_text().splitlines():
        digest,f=line.split()
        assert sha256((here/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==digest,f
def block(fn,j):
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    terms=np.vstack([h.score(h.trial(node(rng,512),fn)) for _ in range(n//512)])
    assert terms.shape==(n,4)
    raw=terms.sum(1)
    upper=raw+2e-8+1e-6*np.abs(terms).sum(1)
    assert np.max(abs(upper))<20
    logs=np.log1p(-.049*upper)
    assert np.max(abs(logs))<4
    low=np.floor((logs-2e-12)*scale).astype(np.int64)
    assert np.max(abs(low))<5*scale and 5*scale*n<2**63
    return dict(j=j,lo=low.sum(),sha=sha256(low.tobytes()).hexdigest(),avg=terms.mean(0),
                mn=raw.min(),mx=raw.max(),ms=raw@raw/n)
def combine(rows):
    assert len(rows)==blocks
    data={k:np.array([z[k] for z in rows]) for k in rows[0]}
    if archive.exists():
        with np.load(archive) as z:
            for k in data:
                if k in ('avg','ms','mx','mn'):continue
                assert np.array_equal(z[k],data[k]),k
        print('aggregate and every row digest match',flush=True)
    else:
        tmp=archive.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**data)
        tmp.replace(archive)
def check():
    verify()
    with np.load(archive) as z:
        assert len(set(z['sha']))==blocks and all(len(str(x))==64 for x in z['sha'])
        assert np.array_equal(z['j'],np.arange(blocks))
        assert z['lo'].dtype==np.int64 and np.max(abs(z['lo']))<5*scale*n
        s=sum(map(int,z['lo']))
        print('lattice units',s)
        print('raw mean terms',z['avg'].mean(0),'range',z['mn'].min(),z['mx'].max(),'RMS',np.sqrt(z['ms'].mean()))
    v=(F('8.5')-F(s,scale))/(F('.049')*N)
    assert v<0
    u=v/F('.636055')
    print('unnormalized scalar upper',float(v),'normalized upper',float(u),flush=True)
    return u
def run(cold=False):
    verify()
    if cold:assert archive.exists()
    if not cold:base.mkdir(exist_ok=True)
    clean,fn=h.prepare()
    rows=[]
    try:
        for j in range(blocks):
            if cold:rows.append(block(fn,j))
            else:
                p=base/('block_%03d.npz'%j)
                if not p.exists():
                    tmp=p.with_suffix('.tmp.npz')
                    np.savez_compressed(tmp,**block(fn,j))
                    tmp.replace(p)
                with np.load(p) as z:rows.append(dict(z))
            assert rows[-1]['j']==j
            print(j,time.strftime('%H:%M:%S'),flush=True)
    finally:clean()
    combine(rows)
if __name__=='__main__':
    if 'formal' in sys.argv:run()
    if 'cold' in sys.argv:run(True)
    check()

