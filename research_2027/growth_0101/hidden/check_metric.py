"""Exact checks for METRIC_ZH.md, using arbitrary rational nodes for the identity."""
from fractions import Fraction as Q
from math import prod

a,b = Q(1,14),Q(1,5)
assert 9*a/6 > Q(972,10000) and 1-4*b > 0
x0 = -(a+b)/(b-a)
assert x0 == Q(-19,9)
assert x0**2-1 < (4+x0)**2
assert b/(1-b) == Q(1,4)
for n in range(1,11):
    nodes = [a+(b-a)*Q(2*j+1,2*n) for j in range(n)]
    weights = [prod(-y/(x-y) for y in nodes if y!=x) for x in nodes]
    for k in [Q(j,12) for j in range(13)]:
        error = 1-sum(w/(1-x*k) for x,w in zip(nodes,weights))
        assert abs(error) == prod(x*k/(1-x*k) for x in nodes)
        assert abs(error) <= Q(1,4)**n
z = 1/(1-Q(3,8))
assert z == Q(8,5)
theta = (z-1)/(1+z)
force = 2/(2-theta)
p = (1+force/2)/2
assert (theta,force,p,1-p) == (Q(3,13),Q(26,23),Q(18,23),Q(5,23))
print("OK: dissipative interval, rational remainder, extrapolation and volume powers")
