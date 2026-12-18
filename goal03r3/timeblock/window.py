"""Simultaneous upper bounds on affine time energies before and after transfer."""
from fractions import Fraction as F
from pathlib import Path
import sys
from mpmath import iv
root=Path(__file__).resolve().parents[1]
R=iv.mpf
iv.dps=45
def rr(x):
    if hasattr(x,'_mpi_'):return x
    x=F(x)
    return R(x.numerator)/x.denominator
ticks=(F(0),F(1,8),F(1))

def collect():
    import static
    import certificate,center,receipt
    raw=static.receipt()
    receipt.risk()
    sys.path.insert(0,str(root/'pupil/audit'))
    from heat_profile import certify
    import m_shift
    certify()
    assert (root/'weakdual/supplement.npz').exists()
    sf=m_shift.sf
    saved=sf.curve
    try:
        sf.curve=m_shift.curve
        tail=sf.tails(True,True)
    finally:
        sf.curve=saved
    # All tests paid jointly including the earlier equal-weight test.
    extra=center.bounds()
    output={}
    for t in ticks:
        for q,key in enumerate(('odd','even')):
            a=raw[t][q]
            if t==1:a=min(a,extra[q])
            # E U >= 0. Discarding a negative main term is conservative.
            v=certificate.root_upper(max(F(0),a)+tail[q])
            print('weighted RMS',t,key,float(v))
            output[key+str(int(t*8))]=v
    assert not any(k in sys.modules for k in ('law','calendar_bound','project'))
    return output
def primary(d):
    # Always even before odd. Unit = weighted L2 time norm / 8.
    data={t:tuple(F(d[k+str(int(t*8))]) for k in ('even','odd')) for t in ticks}
    return Forms(data)

def sample():
    # Synthetic inputs for algorithm validation, never for pricing.
    return Forms({t:(F('1.01e-4')+t*F('3e-5'),F('2.2e-4')+t*F('4.6e-5')) for t in ticks})

class Forms:
    def __init__(self,data):
        self.raw=data
        assert set(data)==set(ticks) and all(v>0 for pair in data.values() for v in pair)
        # Positive cone of the simultaneous half planes. An upper bound at t=1
        # is valid for all smaller t. A price at u<t costs at most t/u times as much.
        self.base=[]
        for k in range(2):
            self.base.append({t:min((max(F(1),t/u) if u else F(1))*data[u][k]**2
                             for u in ticks if u>=t or u) for t in ticks})
    def pole(self,t):
        from math import isqrt
        assert t in ticks
        def up(v):
            a=isqrt((v.numerator*10**30)//v.denominator)
            return F(a+(F(a*a,10**30)<v),10**15)
        return tuple(up(min(y[t],(1-t)*y[F(0)]+t*y[F(1)])) for y in self.base)
    def charge(self,fee):
        # One triangle inequality over all time indices for each sector.
        # Order of the squared prices is [time point][sector].
        def at(t):
            a=iv.sqrt(48+16*rr(t))
            return tuple((8*iv.sqrt(rr(y[t]))+a*rr(d))**2 for y,d in zip(self.base,fee))
        return {t:at(t) for t in ticks}

def hull(E,t,q):
    """Bound sum_pre + t sum_post from three valid simultaneous inequalities."""
    t=F(t)
    assert 0<=t<=1
    a,b=(ticks[0],ticks[1]) if t<=ticks[1] else (ticks[1],ticks[2])
    def linear(x,y):
        return (rr((y-t)/(y-x))*E[x][q]+rr((t-x)/(y-x))*E[y][q]).b
    return min(linear(a,b),linear(ticks[0],ticks[2]),E[b][q].b,E[ticks[-1]][q].b)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==1
    print(collect())
