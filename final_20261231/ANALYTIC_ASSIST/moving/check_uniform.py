"""Deterministic scale/algebra audit of UNIFORM and MASK. No trajectories."""
from fractions import Fraction as F
from math import exp
import itertools

s = F(65,1000)
a2 = F(18,100)**2*3
assert 9-6*a2/s>0 and 1-4*s>0 and 1-3*s>0
# Exact energy cost for selection p=z^2/(1+z^2), dp^2/(p(1-p)).
for z in [F(1,100), F(1), F(4), F(100000)]:
    p = z*z/(1+z*z)
    dp = 2*z/(1+z*z)**2
    assert dp*dp/(p*(1-p)) == 4/(1+z*z)**2 <= 4
    assert p <= z*z
    if z<=1:
        assert 2*p >= z*z
# Single random shift of m^3 sites: no nonzero difference of two
# retained indices is congruent to zero in that sampling lattice.
for R in [F(60),F(601,10),F(811,10),F(200)]:
    m = -((-4*R)//1)
    assert 2*R < m and 64 <= m**3/R**3 <= 65
# Orders are exponents of C after dividing by B=C^2 H.
h = -F(1,3)
fourth = 1
mask_Fisher = max(-2, -1)
marked_noise = h + mask_Fisher
terminal = max(h+marked_noise, -1)
motion = ((h-1)+max(h,(h+fourth)/2))/2
spatial = (h-1+fourth)/2
velocity = F(2,3)-1
assert terminal < h
assert max(motion, spatial, velocity, 2*h+marked_noise, h) < 0
# Test inequality in the endpoint Jensen calculation. Convex combinations.
for f1,f2 in itertools.product([F(1,2),F(3),F(30)], repeat=2):
    from math import log,sqrt
    mean = (f1+f2)/2
    lhs = 2*log((sqrt(f1)+sqrt(f2))/2)
    rhs = 2*log(mean)-(f1*log(f1)+f2*log(f2))/(2*mean)
    assert lhs>=rhs-1e-12
assert 1-.05*2*exp(.025)/float(1-s)>.85
print('PASS; orders relative to B or as specified in proof')
print('terminal / hB',terminal-h,'motion / B',motion,'spatial / B',spatial,
      'large speed / CH',velocity)

