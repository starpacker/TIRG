"""Exact integer/rational checks for the driven factor and the scalar bounds."""
from fractions import Fraction as Q
from itertools import product

def observed(r, s, p, d):
    return -(-6*r+12*p*s)*d/6 + s*(2*p*d+d*d)

def check(d, p, a, l, m, J, f, b, dot):
    first = observed(Q(1), Q(0), p, d)
    second = observed(Q(0), Q(1), p, d)
    assert first == d and second == d*d
    delta = -(J+m)*d - p*d*d/6 - d**3/18
    # b denotes the normalized common-noise contraction 2D <b,w>/18
    driven = -a*l+(l+f)*second/18
    product_drift = d*driven+l*delta-b*(l+f)
    channel = observed((a+J+m)*l, l*p/6, p, d)
    assert product_drift + channel + b*(l+f) == f*d**3/18
    # Product rule for the time test phi=f, phi'=dot of the undriven factor.
    autonomous = 1-a*l+l*second/18
    drift = f*(d*autonomous+l*delta-b*l)+dot*l*d
    channel = f*observed((a+J+m)*l-1, l*p/6, p, d)-dot*l*first
    assert drift + channel + f*b*l == 0

# Separate variables and small distinct rational values avoid sign symmetries.
for values in product((Q(-2,3),Q(4,5)), repeat=9):
    check(*values)
assert Q(2,9) - Q(1,3) < 0
assert -4*10000 + 24 + 1 + 552 + 6 < -10
print("PASS: 512 exact rational substitutions and homogeneous damping margins")
