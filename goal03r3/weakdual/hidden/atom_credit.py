"""Single frozen one-sided static lower event on atom information loss."""
from field import sample,prepare,here,np,sys,Path,time,tempfile
from fractions import Fraction as F
from hashlib import sha256
seed=8436271850931020848924889
N=2**17
n=2048
batch=128
scale=2**44
blocks=N//n
work=Path(tempfile.gettempdir())/'tirg_hidden_atom_01'
archive=here/'atom.npz'
def verify():
    for line in (here/'freeze.sha256').read_text().splitlines():
        wanted,name=line.split()
        assert sha256((here/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==wanted,name
def block(j,fn):
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    rows=[sample(rng,fn,batch) for i in range(n//batch)]
    val=np.concatenate([v for v,_,_ in rows])
    gap=np.concatenate([v for _,v,_ in rows])
    basis=min(a for _,_,a in rows)
    assert np.isfinite(val).all() and val.min()>=0 and basis>.0001
    low=np.maximum(0,val*(1-1e-6)-2e-8)
    z=np.log1p(6*low)-2e-12
    assert np.max(abs(z))<8
    code=np.floor(z*scale).astype(np.int64)
    assert np.max(abs(code))<9*scale and n*9*scale<2**63
    return dict(j=j,lo=code.sum(),sha=sha256(code.tobytes()).hexdigest(),basis=basis,
                mean=val.mean(),square=val@val/n,peak=val.max(),gap=gap.mean(),zeros=(gap<=0).sum())

def check(verbose=True):
    verify()
    with np.load(archive) as data:
        assert np.array_equal(data['j'],np.arange(blocks))
        assert len(set(data['sha']))==blocks and all(len(str(x))==64 for x in data['sha'])
        assert data['lo'].dtype==np.int64 and np.max(abs(data['lo']))<9*scale*n
        assert data['basis'].min()>.0001
        z=sum(map(int,data['lo']))
        if verbose:
            print('sum of lower logs on 2^-44 grid, digest',z,sha256(''.join(data['sha']).encode('ascii')).hexdigest())
            print('diagnostic min basis norm, mean, RMS, maximum, mean gap, gap<=0',
                  data['basis'].min(),data['mean'].mean(),np.sqrt(data['square'].mean()),data['peak'].max(),
                  data['gap'].mean(),data['zeros'].sum())
    raw=(F(z,scale)-11)/(6*N)
    result=max(raw,F(0))/F('.636055')
    if verbose:print('atom static credit, raw and normalized',float(raw),float(result))
    return result

def adjustment():
    """Add to the joint profile numerator once. Also add 4/48 to the storage Q."""
    from mpmath import iv
    assert iv.exp(-11)<iv.mpf('.000016702')
    v=check()
    return (-iv.mpf(v.numerator)/v.denominator).b

def run(cold):
    verify()
    if not cold:work.mkdir(exist_ok=True)
    fn=prepare()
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
            print('independent cold' if cold else 'frozen',j,time.strftime('%H:%M:%S'),flush=True)
    finally:fn[0]()
    data={k:np.array([r[k] for r in rows]) for k in rows[0]}
    if cold or archive.exists():
        with np.load(archive) as old:
            assert set(old.files)==set(data)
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
