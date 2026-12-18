"""Independent vectorized reconstruction from actual state and gate tables.
The integer products in factors.py remain the authority for one-sided pricing.
"""
import numpy as np
from pathlib import Path
import json,csv,hashlib
here=Path(__file__).resolve().parent
root=here.parents[1]
def check():
    assert __debug__
    with np.load(here/'triggers.npz') as data:T=data['trigger']
    assert hashlib.sha256(T.astype('<i4').tobytes()).hexdigest()=='735f7aee397bba50c84e3b086fe212c3ef41ab36f02ddc1041a49de5b237bcb4'
    with (here/'products.csv').open() as fp:
        raw=np.array([list(map(int,row)) for row in csv.reader(fp)],dtype=np.int64)
    eta=np.array([.024,.030,.036])
    total=np.zeros((3,2))
    peak=err=0.
    for j in range(96):
        def load(k):
            return np.load(root/f'research{k:03}'/(('block' if k==53 else 'extra')+f'{j:03}.npz'))
        with load(53) as a:
            rng=np.random.PCG64(0)
            rng.state=json.loads(a['before'].item())[2]
            p=a['probs']
            U=np.random.Generator(rng).uniform(size=len(p))
            assert rng.state==json.loads(a['after'].item())[2]
        X=np.load(root/f'research162/state{j:03}.npy')
        q=np.exp(.1375*np.minimum(0,X[:,0]**2-11.25))
        peak=max(peak,np.max(q*T[j]/(1e6*8*p)))
        assert peak<.99*eta.min()
        costs=np.full((3,4096),np.inf)
        broad=(U<8*p)
        fine=(U<p)
        for k in (53,161,176,199,204):
            with load(k) as data:
                row=data['select' if k==53 else 'rows']
                key=2 if k==204 else 1 if k==199 else 0
                assert np.all(np.isposinf(costs[key,row]))
                costs[key,row]=np.maximum.accumulate(data['vals'],axis=1)[:,27:43].mean(axis=1)
        assert np.array_equal(np.isfinite(costs),[broad,broad,fine])
        assert (j,broad.sum(),fine.sum())==tuple(raw[j,:3])
        scores=costs[:,broad]*q[broad]*.628/(8*p[broad])
        best=np.minimum.accumulate(scores,axis=0)
        for n,c in enumerate(eta):
            assert raw[j,3+4*n]==raw[j,4+4*n]==0
            paired=np.minimum(.99,best/c)
            z=paired[:2]-8*fine[broad]*(paired[:2]-paired[2])
            assert z.max()<1
            value=np.log1p(-z).sum(axis=1)
            rounding=raw[j,5+4*n:7+4*n]*1e-13
            diff=value-rounding
            assert diff.min()>-1e-10 and diff.max()<1e-6
            err=max(err,diff.max())
            total[n]+=value
    print('peak qT*/s0, smallest allowed threshold, max log discrepancy',peak,.99*eta.min(),err)
    print('all 96 blocks log pairs',total)
    assert err<1e-6
if __name__=='__main__':check()
