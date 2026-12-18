"""Read-only cold reconstruction of the 256 existing auxiliary direction blocks."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import sys,time
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'a_lower'/'cone'))
import formal as a
import numpy as np
def test():
    tic=time.perf_counter()
    cpu=time.process_time()
    owner,fn=a.build()
    pack=a.structure()
    assert a.block==131072 and a.nblock==256 and a.seed==57012474025628027503854883370
    H=np.zeros((len(a.radii),a.maxi),dtype=np.int64)
    digest=[];peaks=[];means=[]
    print('start',time.strftime('%Y-%m-%d %H:%M:%S'),'workers',4,flush=True)
    def one(i):return a.work(fn,pack,i)
    with ThreadPoolExecutor(4) as pool:
        for j,h,d,m,u in pool.map(one,range(256)):
            assert len(digest)==j and np.all(h.sum(1)==a.block)
            H+=h;digest.append(d);peaks.append(m);means.append(u)
            if (j+1)%32==0:print('blocks',j+1,flush=True)
    print('digest',sha256(H.tobytes()).hexdigest(),flush=True)
    # No access to the archived histogram until all fresh rows are complete.
    with np.load(a.here/'sphere.npz') as f:
        assert np.array_equal(digest,f['hashes'])
        assert np.array_equal(H,f['histograms'])
        assert np.array_equal(peaks,f['mx'])
        assert np.array_equal(means,f['means'])
    print('all 256 block digests, maxima, means and total histogram match')
    print('finish',time.strftime('%Y-%m-%d %H:%M:%S'),'elapsed',time.perf_counter()-tic,'CPU',time.process_time()-cpu)
if __name__=='__main__':
    assert __debug__
    test()
