"""Generic clipped T4 price, upper bound before normalization, and TV after."""
from fractions import Fraction as F
try:from .prefix import bound
except ImportError:from prefix import bound
def tail(U,p):
    U=F(U)
    assert p in (1,2) and U>0
    def part(k,b):
        z=k//p
        return F((z-1)**(z-1),z**z)*F(b)**z/U**(z-1)
    return min(part(8,'2.106'),part(10,'2.559'))
def quote(n,L,U):
    L,U=F(L),F(U)
    assert 0<=L<U
    e,t=bound(n)
    a=e+L+tail(U,1)
    b=e+L+tail(U,2)
    assert a<1
    return dict(rms=b,l1=a,missing_mass=a,TV_after_normalization=min(F(1),t+a),TV_K_to_H=t)
if __name__=='__main__':
    for U in (4,6,8,10,12,16,32,64):
        print('U, L1 and L2 clipping only',U,float(tail(U,1)),float(tail(U,2)))
    for n in range(48,65):
        q=quote(n,0,16)
        print('step, RMS before, TV after',n,float(q['rms']),float(q['TV_after_normalization']))
