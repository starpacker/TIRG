"""Deterministic checks of algebra in the drift estimate. No trajectories."""
from fractions import Fraction as F
from math import pi, cos, tan, fsum, sqrt

for u in range(-20,21):
    for v in range(-20,21):
        bound = (u*abs(u)-v*abs(v))**2
        assert (u-v)**4 + (u-v)**2*(u**2+v**2) <= 6*bound
        assert 0 <= u**4-v**4-4*v**3*(u-v) <= 12*bound

for m in (3,4,6,10,20,40,100):
    angles = [(2*i+1)*pi/(2*m) for i in range(m)]
    rr = [(1-cos(t))/16 for t in angles]
    ww = [(-1)**i/(m*tan(t/2)) for i,t in enumerate(angles)]
    assert fsum(abs(w)/sqrt(r) for w,r in zip(ww,rr)) < 8*m
    assert fsum(abs(w)/r for w,r in zip(ww,rr)) < 24*m*m
    for j in range(m):
        assert abs(fsum(w*(8*r)**j for w,r in zip(ww,rr))-int(j==0)) < 2e-13
    for k in [0,.03125,.125,.625,.999,1]:
        assert abs(1-fsum(w/(1-r*k) for w,r in zip(ww,rr))) <= 8.0**(-m)*sum(map(abs,ww))*8/7+2e-13

c = [F(-3,2), F(2), F(-1,2)]
assert [sum(w*i**k for i,w in enumerate(c)) for k in range(3)] == [0,1,0]
t = F(2,5)
assert 1-t == F(3,2)*t == F(3,5)
assert -F(3,2)+(3-F(3,5))*(1+F(1,4))/2 == 0
print('PASS: secants, quartic remainder, Chebyshev weights, stencil and critical powers')
