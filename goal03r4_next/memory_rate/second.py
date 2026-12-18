"""Optional sharpened correction using the optimizer from memory_four."""
from pathlib import Path
from math import isqrt
from fractions import Fraction as F
import sys
d=Path(__file__).resolve().parents[1]/'memory_four'
sys.path.insert(0,str(d))
import check
def root(y,n):
    a=isqrt((y.numerator*10**(2*n))//y.denominator)
    m,M=F(a,10**n),F(a+1,10**n)
    assert m*m<=y<M*M
    return m,M
def calc():
    low,high=check.certificate()
    x=list(map(int,(d/'design.txt').read_text().splitlines()[0].split()))
    assert len(x)==10
    # r solves Pi(r^3)=r. The unit-L2 w=sqrt(B) r.
    def J(delta):
        f={k:x[check.S.index(check.shell(k))]+delta for k in check.W}
        assert min(f.values())>0
        t=0
        for i in f:
            for j in f:
                k=tuple(-a-b for a,b in zip(i,j))
                t+=9*check.dot(k)*f[i]*f[j]*f.get(k,0)
        return F(t,2*10**150)
    h,g=F(1,1000),F(1,50)
    l=4*g*J(-10**8)*root(low/h,48)[0]
    u=4*g*J( 10**8)*root(high/h,48)[1]
    assert 0<l<u and u-l<F('1e-35')
    print('active correction, displayed outwards')
    print(check.display(l,35),check.display(u+F('1e-35'),35))
if __name__=='__main__':
    assert __debug__
    calc()
