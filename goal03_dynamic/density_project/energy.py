"""D_R on the constrained subspace plus an ordinary Dirichlet term."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_multiply'))
import price as h
from price import F,up,sqrt
R=144
C=F('1.02')
b=h.b
eta=h.eta
def bounds(k):
    assert k>=0
    s=h.limits(R,C)
    t=(1+k)/(1-eta)
    x=t*(b-h.a0*h.a0/h.d0)+R*(C-1)
    y=2*t*h.a0*sqrt(h.p2)/h.d0
    z=t*(b-h.p2/h.d0)-R
    return h.quadratic(x,y,z,s)
if __name__=='__main__':
    for i in range(0,21,2):print(i,up(bounds(F(i,100))))
