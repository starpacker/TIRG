"""Direct three-mode polynomial moments and all-mode real-space contractions."""
from fractions import Fraction as F
from itertools import product
from math import prod,factorial
import numpy as np
import thermal_norm as th
def scalar():
    # Constant plus one pair of sine and cosine modes of the same variance.
    # p = X0^2, q = Xsin^2 + Xcos^2. Then integral X^4 = p^2 + 6pq + 3q^2/2.
    for c in (F('1.71'),F('2.8'),F(5)):
        K={(i,0,0):9*i*i for i in (-1,0,1)}
        m,v,t=th.sums(c,K)
        h={(0,0):-(c-1)*m/2+m*m/8,(1,0):(c-1)/2,(0,1):(c-1)/2,
           (2,0):F(-1,24),(1,1):F(-1,4),(0,2):F(-1,16)}
        def expected(k):
            total=F(0)
            for row in product(h,repeat=k):
                i,j=map(sum,zip(*row))
                total+=prod(h[u] for u in row)*prod(range(1,2*i,2))*c**(-i)*factorial(j)*(2/(9+c))**j
            return total
        assert expected(1)==0 and expected(2)==v and expected(3)==t
        print('three modes exactly matched',c,float(v),float(t))
def field():
    c=F('2.8')
    K={i:9*sum(t*t for t in i) for i in product(range(-3,4),repeat=3) if sum(t*t for t in i)<=9}
    m,v,t=th.sums(c,K)
    # Direct real Gaussian covariance, not a sample.
    nodes=np.indices((13,)*3).reshape(3,-1).T
    C=(np.cos((2*np.pi/13)*(nodes@np.array(list(K)).T))@
       np.array([float(1/(j+c)) for j in K.values()])).reshape((13,)*3)
    def two(a,b,d):
        conv=np.fft.ifftn(np.fft.fftn(C**a)*np.fft.fftn(C**b)).real/C.size
        return np.mean(conv*C**d)
    b=float((c-1)/2-m/4)
    v0=2*b*b*np.mean(C**2)+np.mean(C**4)/24
    t0=8*b**3*two(1,1,1)-3*b*b*np.mean(C**2)**2+b*two(1,1,3)-two(2,2,2)/8
    print('all modes, absolute differences in trace, second and third',abs(float(m)-C.flat[0]),abs(float(v)-v0),abs(float(t)-t0))
    assert max(abs(float(m)-C.flat[0]),abs(float(v)-v0),abs(float(t)-t0))<1e-12
if __name__=='__main__':
    assert __debug__
    scalar();field()
