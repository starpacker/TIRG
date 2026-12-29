"""Exact comparison at h=1/250 using five distinct rates."""
from fractions import Fraction as F
from math import prod,factorial
def interval(w):
    x=F(-w,250)
    assert -1<=x<0
    lo=sum(x**i/factorial(i) for i in range(32))
    return lo,lo+x**32/factorial(32)
rates=(53,110,190,250,92)
v={w:interval(w) for w in rates}
a=b=0
for w,(l,r) in v.items():
    lo=hi=F(w*w,prod(rates))
    for t,(u,z) in v.items():
        if w==t: continue
        assert (l-z)*(r-u)>0
        den=[abs(l-z),abs(r-u)]
        lo*=(1-z)/max(den)
        hi*=(1-u)/min(den)
    if sum(t<w for t in rates)%2:a-=hi;b-=lo
    else:a+=lo;b+=hi
assert 0<a<b
print("norm",float(a),float(b),"necessary",float(F(1999,1000)/b))
assert F(1999,1000)>11507692*b
