"""A posteriori simultaneous bounds for the unchanged profile statistic."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import numpy as np
import sys
from mpmath import iv
here=Path(__file__).resolve().parent
profile=here.parents[1]/'visible/profile'
sys.path.insert(0,str(here))
import chaos,enclosure

def input_data():
    path=profile/'joint_1024.npz'
    for line in (profile/'freeze.sha256').read_text().splitlines():
        wanted,name=line.split()
        assert sha256((profile/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==wanted,name
    assert sha256(path.read_bytes()).hexdigest()=='d5469de7a2e662630d827514aa7e5624d4c0d56c57caef993c2e273d5edd0274'
    with np.load(path) as z:
        assert np.array_equal(z['j'],np.arange(1024))
        assert len(set(z['sha']))==1024 and all(len(str(t))==64 for t in z['sha'])
        assert z['lo'].dtype==np.int64 and np.max(z['lo'])<=0
        a=-sum(map(int,z['lo']))
        assert z['maximum'].shape==(1024,5) and np.isfinite(z['maximum']).all()
        # These are bounds on stored row evaluations only, not population caps.
        u=max(sum(abs(F(float(t))) for t in row) for row in z['maximum'])
        assert np.min(z['maximum'])>=0 and u<F('1.49')
        print('profile maximum sum over the observed blocks, old log units',float(u),a)
    return a

def stat():
    """Upper on profile E_gamma T / Z. Does not include epsilon or any storage."""
    from enclosure import rr,R
    from runpy import run_path
    iv.dps=40
    assert run_path(str(profile/'range_price.py'))['bound']()>R('.61')
    a=input_data()
    assert chaos.price()<F('.06754')**12
    excess=enclosure.verify()
    k=2
    L=11600//2**k
    t=F('.999')/L
    b=t*F('1.5')
    # Sum of minus logarithms at the dyadic level, by the row transformation.
    logcost=F(2**k*a,2**44)*(1+b/(2*(1-b)))
    risk=10+iv.log(k*(k+1))
    price=(risk+rr(logcost))/(2**26*rr(t))
    out=(price+excess)/R('.61713520')
    print('L, simultaneous risk, loss coefficient, truncated, excess, profile without epsilon',
          L,iv.exp(-10).b,risk.b,price.b,excess,out.b)
    return out.b
if __name__=='__main__':stat()
