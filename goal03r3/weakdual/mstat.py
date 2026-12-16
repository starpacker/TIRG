"""Static scalar likelihood calibration. No physical dynamics or proposals."""
from fixed import *
from hashlib import sha256
from decimal import Decimal as D,localcontext
from fractions import Fraction as F
count=2**20
thresholds=np.arange(4,36)
def sample():
    rng=np.random.Generator(np.random.PCG64DXSM(30960373506303941261849771))
    tmp,fn=force.prepare()
    h=sha256()
    hits=np.zeros(len(thresholds),dtype=np.int64)
    for _ in range(count//128):
        x=aux(rng,128)/np.sqrt(q)
        G=fn(x,x)[3]
        m=np.sqrt(.0005*norm(((1-a)/.001*x-G)))+1e-8
        assert np.isfinite(m).all()
        h.update(m)
        hits+=(m[:,None]>thresholds[None,:]/100).sum(0)
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(fn.library._handle)
    tmp.cleanup()
    np.savez_compressed(here/'m_counts.npz',sha=h.hexdigest(),hits=hits)
def KLupper(k):
    # Exact Chernoff bound at a suggested decimal, monotone in the probability.
    if k==count:return F(1)
    x=k/count
    y=x+np.sqrt(2*x*13/count)+26/count
    y=min(y,1.)
    with localcontext() as c:
        c.prec=72
        u=D(k)/D(count)
        v=D(int(y*10**10)+1)/D(10**10)
        if v>=1:return F(1)
        assert v>u
        loss=(1-u)*((1-u)/(1-v)).ln()
        if k:loss+=u*(u/v).ln()
        assert count*loss>D('13.0000000001')
        return F(v)
def bounds():
    hits=np.load(here/'m_counts.npz')['hits']
    return [(F(int(k),100),KLupper(int(z))) for k,z in zip(thresholds,hits)]
if __name__=='__main__':
    if '--compute' in sys.argv:sample()
    print([(float(x),float(p)) for x,p in bounds()])
