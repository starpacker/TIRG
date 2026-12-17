"""Read-only re-evaluation of archived supplementary rows for the final pupil test."""
import os,sys
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
from hashlib import sha256
import numpy as np
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base))
import retest
def check():
    names=['tails_256.npz','tails_512.npz','extra_256.npz','extra_512.npz']
    d=[sha256((base/p).read_bytes()).hexdigest() for p in names]
    for p,y in zip(names,d):print(p,y,flush=True)
    with np.load(base/names[0]) as x,np.load(base/names[1]) as y:
        assert np.array_equal(x['sha'],y['sha'][:256])
        assert (x['top']<=y['top']).all()
        assert np.array_equal(x['t'],y['t']) and np.array_equal(x['scale'],y['scale'])
        tab=retest.table(512)
        old=retest.table(256)
        shared=set(tab).intersection(old)
        assert all(np.array_equal(tab[i],old[i]) for i in shared)
        print('final rows, shared with first stage',len(tab),len(shared),flush=True)
        rows=sorted(tab)
        counts=np.zeros(len(rows),int)
        ranks=y['top']
        idx=y['idx']
        assert np.all((np.diff(ranks,axis=0)>=0))
        assert np.all(np.diff(np.sort(idx,axis=0),axis=0)>0)
        augmented=np.concatenate([np.broadcast_to(ranks[0],ranks.shape),ranks],axis=0)
        for i,row in enumerate(rows):
            a,b,c=np.nonzero(idx==row)
            counts[i]=len(a)
            augmented[128+a,b,c]=np.minimum(tab[row][b,c],ranks[a,b,c])
        end=np.sort(augmented,axis=0)[128:]
        assert np.array_equal(end,retest.ceiling(512,ranks,idx))
        print('matched row tags, changed upper entries',counts.sum(),(end!=ranks).sum(),flush=True)
    # Deterministic replay only. Never call retest.main with a positive argument.
    result=retest.run(rows)
    assert set(result)==set(rows)
    for i in rows:
        assert np.array_equal(result[i],tab[i])
    print('matched frozen supplementary maxima',len(rows),'by',3*272,flush=True)
    assert d==[sha256((base/p).read_bytes()).hexdigest() for p in names]
if __name__=='__main__':check()
