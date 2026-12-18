"""Antipodal expansion of a shift norm. One static field per row."""
from tangent import *
from hashlib import sha256
from multiprocessing import get_context
import atexit,tempfile
seed=8005585453298636298946131
n=65536
blocks=64
radii=np.arange(37)/8
ranks=[1,8,32]
temp=Path(tempfile.gettempdir())/'tirg_norm_local_v1'
archive=here/'norms.npz'
def verify():
    for row in (here/'freeze.sha256').read_text().splitlines():
        v,f=row.split()
        assert sha256((here/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==v,f
def start():
    global fn
    tmp,fn=force.prepare()
    atexit.register(release,tmp,fn)
def compute(j):
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    x=aux(rng,n)/np.sqrt(q)
    digest=sha256(x.tobytes()).hexdigest()
    m,y=map(np.concatenate,zip(*[simple(b,fn) for b in np.split(x,n//256)]))
    t=radii[None,:]
    old=poly(m[:,None],y[:,None],t)
    pick=np.unique(np.argpartition(-old,128,axis=0)[:128])
    msk=pick[np.arange((len(pick)+7)//8*8)%len(pick)]
    sv=detail(np.ascontiguousarray(x[msk]),fn)[:len(pick)]
    exact=poly(m[pick,None],y[pick,None],t,sv[:,None])
    old[pick]=np.minimum(old[pick],exact)
    assert np.all(np.isfinite(old))
    ub=np.ceil((old+1.e-7+abs(old)*1.e-7)*10**8).astype(np.int64)
    top=-np.sort(-ub,axis=0)[:max(ranks)]
    return dict(j=j,sha=digest,top=top,picked=len(pick),max_svd=sv.max(),max_abs=m.max())
def save(j):
    path=temp/f'{j:03d}.npz'
    if not path.exists():
        tmp=path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**compute(j))
        tmp.replace(path)
    with np.load(path) as data:return dict(data)
def run(cold,workers):
    verify()
    if not cold:temp.mkdir(exist_ok=True)
    with get_context('spawn').Pool(workers,initializer=start) as pool:
        rows=[]
        for j,z in enumerate(pool.imap(compute if cold else save,range(blocks))):
            assert z['j']==j
            rows.append(z)
            print('cold' if cold else 'formal',j,z['picked'],time.strftime('%T'),flush=True)
        pool.close()
        pool.join()
    out={k:np.array([z[k] for z in rows]) for k in rows[0]}
    if cold or archive.exists():
        with np.load(archive) as old:
            assert set(old.files)==set(out)
            for k in out:assert np.array_equal(old[k],out[k]),k
        print('All fields matched in a separate cold reconstruction')
    else:
        tmp=archive.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,**out)
        tmp.replace(archive)
    receipt()
def receipt():
    verify()
    with np.load(archive) as d:
        assert np.array_equal(d['j'],np.arange(blocks))
        assert len(set(d['sha']))==blocks and d['top'].shape==(64,32,37)
        assert d['top'].dtype==np.int64 and d['top'].min()>0
        a=-np.sort(-np.vstack(d['top']),axis=0)[np.array(ranks)-1,:]
        print('sha and total number of local matrices',sha256(''.join(d['sha']).encode()).hexdigest(),d['picked'].sum())
        for k,row in zip(ranks,a):print('rank',k,*row)
    return a
if __name__=='__main__':
    assert __debug__
    if len(sys.argv)==1:receipt()
    else:
        assert sys.argv[1] in ('formal','cold')
        run(sys.argv[1]=='cold',int(sys.argv[2]))
