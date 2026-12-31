"""Time-window lemma: exact arithmetic, no trajectories."""
from fractions import Fraction as F

t=F('.468')
# exp(2t) <= (1-2t/16)^(-16)
ct=F(8,3)*((1-2*t/16)**(-16)-1)/t
assert ct < 10
assert 2*F('1e-7')*F('4.4')*ct < F('1e-3')/4
assert 9*F('.065')-6*F('.0972')>0
assert 1+30*F(1,10)==4
assert 1-5*F(1,10)>0
# Put h=R^-p l^-q. Need h^a l^b R^2 = O(1) for bad volume h^4 l^2.
a=1+4*F(2,3)
b=2*F(2,3)
p,q=2/a,b/a
assert (p,q)==(F(6,11),F(4,11))
assert F(2,3)-p==F(4,33)
print('PASS conditional window: C2 < 10, bad space-time measure exponent 4, exponents',p,q)
