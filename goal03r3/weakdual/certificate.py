"""Final, joint-event upper prices. Requires complete merged checkpoints."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import numpy as np
import center,transport
here=Path(__file__).resolve().parent
def ceiling(x):
    return (x.numerator+x.denominator-1)//x.denominator
def root_upper(x):
    assert x>=0
    n=10**15
    z=ceiling(x*n*n)
    a=isqrt(z)
    return F(a+(a*a<z),n)
def joint():
    for path in ('main.npz','upper.npz','m_counts.npz'):
        if not (here/path).exists():raise FileNotFoundError(path)
    m=center.bounds()
    s=here/'supplement.npz'
    h=transport.costs(np.load(here/'upper.npz')['top'],np.load(s)['top'] if s.exists() else None)
    u=[root_upper(max(F(0),a)+b) for a,b in zip(m,h)]
    print('T4 odd,even',*[float(x) for x in u])
    print('target, upper even and odd, each x 1e-9')
    for cap,even,odd in [('.7',14240,18650),('.8',8440,11130),('.9',5126,6847),('1',3191,4345),('true',495,955)]:
        print(cap,ceiling(u[1]*10**9)+even,ceiling(u[0]*10**9)+odd)
    return u
if __name__=='__main__':joint()
