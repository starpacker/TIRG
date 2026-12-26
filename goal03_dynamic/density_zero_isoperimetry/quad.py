"""Positive envelope for all dyadic cells without subtraction at far endpoints."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
import numpy as np
import mpmath as mp
from pathlib import Path
base=Path(__file__).resolve().parent
@lru_cache(None)
def quadrature():
    mp.iv.dps=95
    iv=mp.iv
    def pos(a):
        x=float(a.b)*(1.+1.e-12)
        assert a>0 and iv.mpf(x)>a
        return x
    sd=iv.sqrt(iv.mpf('2.974'))
    norm=sd/iv.sqrt(2*iv.pi)
    b=iv.mpf('.824')
    cells=[];tails=[]
    for sign in [1,-1]:
        for i in range(512):
            m=iv.mpf(2*i+1)/128
            f=lambda x:norm*iv.exp(-iv.mpf('1.487')*(sign*x-b)**2)
            # midpoint error controlled by the tangent Gaussian envelope.
            z=(m-sign*b)*iv.mpf('2.974')/128
            q=iv.mpf(1)
            for k in range(19,0,-1):q=1+q*z*z/(2*k*(2*k+1))
            cells.append(pos(f(m)*(q+iv.mpf('1.e-38'))/64))
        # (u/8)^20 <= exp(2.5(u-8)).
        tails.append(pos(f(8)/(iv.mpf('2.974')*(8-sign*b)-iv.mpf('2.5'))))
    return np.array(cells+tails,'<f8').tobytes()
if __name__=='__main__':
    x=np.frombuffer(quadrature(),'<f8')
    print(x[:1024].sum(),x[-2:])
