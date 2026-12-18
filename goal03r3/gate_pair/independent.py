"""Independent FFT and vectorized reconstruction from actual state and gate tables.
The integer products in factors.py remain the authority for one-sided pricing.
"""
import numpy as np
from pathlib import Path
import json,csv,hashlib
here=Path(__file__).resolve().parent
root=here.parents[1]
import sys
sys.path.insert(0,str(root/'research053'))
import replay
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq
K=3*np.stack(np.meshgrid(fftfreq(13)*13,fftfreq(13)*13,rfftfreq(13)*13,indexing='ij'))
weight=((K*K).sum(0)<=81.5)*(1+(K[2]>0).astype(int))
def charges(block):
    replay.g.bit_generator.state=json.loads(block['before'].item())[0]
    ids=block['ids']
    total=int(block['total'])
    keys=[]
    margin=1.
    for start in range(0,total,256):
        x=replay.sample(min(256,total-start))
        y=x[ids[(ids>=start)&(ids<start+len(x))]-start]
        if not len(y):continue
        def inv(z):return irfftn(z,s=(13,13,13),axes=(-3,-2,-1),norm='forward',workers=1)
        z=inv(y)
        grad=sum(inv(1j*v*y)**2 for v in K)
        action=[]
        for r in (1.48,2.28):
            b=rfftn(grad-r*z*z-(114-3.36*r),axes=(-3,-2,-1),norm='forward',workers=1)
            action.append((abs(b)**2*weight).sum((1,2,3)))
        u=1.0002e-7*np.maximum(*action)+5001e-7*(.092**3/.12)**2
        thresholds=np.array([625,784,961,1296,1936])*1e-6
        keys.append(np.searchsorted(thresholds,u))
        margin=min(margin,abs(u[:,None]-thresholds).min())
    assert replay.g.bit_generator.state==json.loads(block['after'].item())[0]
    labels=np.concatenate(keys)
    assert labels.shape==(4096,) and margin>1e-10
    return labels,margin
def check():
    assert __debug__
    with np.load(here.parent/'gate_soft/triggers.npz') as data:T=data['trigger']
    assert hashlib.sha256(T.astype('<i4').tobytes()).hexdigest()=='735f7aee397bba50c84e3b086fe212c3ef41ab36f02ddc1041a49de5b237bcb4'
    with (here/'products.csv').open() as fp:
        rows=list(csv.reader(fp))
        raw=np.array([list(map(int,row[:22])) for row in rows],dtype=np.int64)
    eta=np.array([.024,.030,.036])
    total=np.zeros((3,2))
    peak=err=0.
    minsep=1.
    for j in range(96):
        def load(k):
            return np.load(root/f'research{k:03}'/(('block' if k==53 else 'extra')+f'{j:03}.npz'))
        with load(53) as a:
            rng=np.random.PCG64(0)
            rng.state=json.loads(a['before'].item())[2]
            p=a['probs']
            grades,sep=charges(a)
            minsep=min(sep,minsep)
            assert hashlib.sha256(np.asarray([grades,grades],dtype='u1').tobytes()).hexdigest()==rows[j][22]
            gamma=np.array([.370,.400,.450,.500,.550,.628])[grades]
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
        scores=costs[:,broad]*q[broad]*gamma[broad]/(8*p[broad])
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
    print('all direct Fourier label hashes agree, minimum separation',minsep)
    print('peak qT*/s0, smallest allowed threshold, max log discrepancy',peak,.99*eta.min(),err)
    print('all 96 blocks log pairs',total)
    assert err<1e-6
if __name__=='__main__':check()
