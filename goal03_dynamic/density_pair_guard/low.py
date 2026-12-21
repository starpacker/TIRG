"""Upper Gram blocks on A2 terminal ranks from inputs m=1..6, valid on ten time columns."""
from pathlib import Path
import sys,json
import numpy as np
rootp=Path(__file__).resolve().parent
length=[0,1,1,1,1,1,4,2,1,0,0]
def make():
    s=json.loads((rootp.parent/'density_lag_two/six.json').read_bytes())
    proj=json.loads((rootp/'project.json').read_bytes())
    z=np.load(rootp.parent/'density_bern_two/forms.npz')
    out={}
    for k,t in proj.items():
        x=s['merged6_'+k]
        names=t['labels']
        assert names==s['norm6_'+k]['labels']
        for n in range(1,11):
            r=length[n]
            g={lab:z[f'{lab}_0_{n}'][:r] for lab in names}
            trace=sum(np.trace(d,axis1=1,axis2=2)for d in g.values())
            if n<=5:
                # Two different compression bases. Their stacked rows need not be orthogonal.
                trace=np.array([sum(x['earlier'][n])+sum(x['new'][n])])
                assert trace[0]>=0
            assert np.all(trace>=0)
            for lab in names:
                for axis in range(3):
                    name=f'{lab}_{axis}_{n}'
                    G=z[name][:r].copy()
                    assert len(G)==r
                    if n==6:
                        # The small diagonal linear response uses two different projection
                        # conventions. Remove both and pay the true term directly.
                        G=np.delete(G,1,axis=0)
                        base=np.delete(trace,1)
                    else:base=trace
                    G=.5*(G+G.transpose(0,2,1))
                    f=(1 if axis==0 else n)*base
                    R=G+np.eye(10)*f[:,None,None]*4e-9
                    assert np.all(np.linalg.eigvalsh(R)>=-1e-35)
                    out[name]=R
    assert len(out)==990
    return out
if __name__=='__main__':
    data=make()
    print('keys',len(data))
    if '--save'in sys.argv:
        with (rootp/'low.npz').open('xb')as stream:np.savez_compressed(stream,**data)
    else:
        with np.load(rootp/'low.npz')as z:
            for k,t in data.items():np.testing.assert_array_equal(z[k],t)
