"""Precommitted single-time bound. Original passive Gibbs prior, no movie input."""
from pathlib import Path
import os,sys,time
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
from onefield import np,estimate,field
seed=720399332142407615889120246120014641
blocks=128
n=16384
batch=256
here=Path(__file__).resolve().parent
def part(k):
    assert 0<=k<blocks and n%batch==0
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,k])))
    vals=[]
    for _ in range(n//batch):
        w,b,r,*_=estimate(field(rng,batch))
        high=np.minimum(1700.,r*b*(1+1e-6)+1e-6)
        U=((1+1e-6)*w+1e-6)*np.maximum(0.,high-206.)**2
        assert np.isfinite(U).all() and U.min()>=0 and U.max()<10200000
        vals.append(np.ceil(U*10**6+1).astype('<i8'))
    vector=np.concatenate(vals)
    assert 0<vector.max()<11*10**12 and 0<vector.sum()<2**62
    return dict(k=k,sha=hashlib.sha256(vector.tobytes()).hexdigest(),size=len(vector),
                total=int(vector.sum()),mx=int(vector.max()),positive=int(sum(vector>1)))
def main():
    assert __debug__ and len(sys.argv)==2 and sys.argv[1] in ('run','replay')
    rows=here/'formal.jsonl'
    proofs=here/'freeze.md'
    frozen=proofs.read_text(encoding='utf8')
    for src in (here/'formal.py',here/'onefield.py'):
        assert hashlib.sha256(src.read_bytes().replace(b'\r\n',b'\n')).hexdigest() in frozen
    old=rows.read_text(encoding='ascii').splitlines() if rows.exists() else []
    seen=[json.loads(line) for line in old]
    assert [r['k'] for r in seen]==list(range(len(seen)))
    replay=sys.argv[1]=='replay'
    if replay:assert len(seen)==blocks
    start=time.perf_counter()
    begin=0 if replay else len(seen)
    with ProcessPoolExecutor(max_workers=4) as pool:
        for row in pool.map(part,range(begin,blocks)):
            k=row['k']
            if replay:assert row==seen[k]
            else:
                with rows.open('ab') as f:f.write((json.dumps(row,sort_keys=True)+'\n').encode('ascii'))
            if (k+1)%8==0:print('through',k,'seconds',round(time.perf_counter()-start,3),flush=True)
if __name__=='__main__':main()
