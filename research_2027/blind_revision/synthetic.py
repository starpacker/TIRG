"""Only synthetic trajectories. Verify algebra and the detector plumbing."""
import numpy as np
from blind import analyze,N
from pack_trap import bitstream,directory,specs
from sources import digest
from pathlib import Path
import tempfile, math
def check():
    with tempfile.TemporaryDirectory() as d:
        rng=np.random.default_rng(771)
        for period in [4240,7349,None]:
            x=.072*rng.normal(size=N)
            if period:x[np.arange(N)%period*2<period]*=3
            bits,c=bitstream(x)
            p=Path(d)/(digest(bits)+'.bits')
            p.write_bytes(bits)
            v=analyze(p)
            print('artificial',period,v)
            assert v['on']==bool(period)
            if period:assert abs(period/v['period']-1)<=.01
    # Random all-even reversible Markov chains and fixed sign tilts.
    for j in range(100):
        a=rng.random((8,8))
        a+=a.T
        pi=a.sum(axis=1)/a.sum()
        P=a/a.sum(axis=1)[:,None]
        D=rng.uniform(-1,1,(8,8))
        K=P*(1+(D-D.T)/2)
        for cycles in (1,2,3,7,16):
            assert pi@np.linalg.matrix_power(K,cycles)@np.ones(8)<=1+1e-10
    print('PASS 500 product bounds')
if __name__=='__main__':check()
