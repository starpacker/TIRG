"""Rebuild the historical 162 centers from the 053 Gaussian proposal indices.
Recheck every *historical* acceptance decision and the consistency of R.
No simulation of physical time. All writes disabled.
"""
from pathlib import Path
import sys,json
import numpy as np
from scipy.fft import irfftn
here=Path(__file__).resolve().parent
base=here.parents[1]
src=base/'research162/state.py'
g={'__file__':str(src)}
exec(src.read_text().split('for j in range(96):')[0],g)
replay=g['replay']
def verify():
    from price import radius
    gap=1e6
    err=dr=0.
    for j in range(96):
        with np.load(base/f'research053/block{j:03}.npz') as old:
            assert json.loads(old['before'].item())==[r.bit_generator.state for r in replay.rng]
            values=[]
            ids=[]
            for start in range(0,int(old['total']),512):
                z=replay.sample(min(512,int(old['total'])-start))
                # 13-grid, exactly integrates the quartic in real arithmetic.
                v=irfftn(z,s=(13,13,13),**g['params'])
                cost=np.mean((v**2-1.65)**2,axis=(1,2,3))/24
                d=np.log(replay.a.random(len(v)))+cost
                gap=min(gap,abs(d).min())
                take=np.flatnonzero(d<0)[:4096-len(ids)]
                ids.extend((take+start).tolist())
                if len(take):values.append(g['vals'](z[take]))
            assert np.array_equal(ids,old['ids'])
            assert np.array_equal(np.flatnonzero(replay.b.random(4096)<old['probs']),old['select'])
            assert json.loads(old['after'].item())==[r.bit_generator.state for r in replay.rng]
            actual=np.concatenate(values)
            expected=np.load(base/f'research162/state{j:03}.npy')
            err=max(err,abs(actual-expected).max())
            dr=max(dr,abs(radius(old)-expected[:,0]**2).max())
            assert err<1e-8 and dr<1e-9 and gap>1e-11
            if j%12==11:print('blocks, min gap, max state error, max R error',j+1,gap,err,dr,flush=True)
if __name__=='__main__':verify()
