"""Exact scalar bounds for CONDITIONAL_ACTIVE_ZH.md. No physical integrations."""
from fractions import Fraction as Q


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


pi0, pi1 = Q('3.14159'), Q('3.14160')
n0, n1 = 4*pi0/3, 4*pi1/3
r, b, ell = Q('.8'), Q('.234'), Q('.21')
d = Q('5.4')+r/6
a2 = Q('.0972')
g0, g1 = (Q(3, 4)**2*n/d for n in (n0, n1))
C = 162-81*a2/(4*ell)
check(C > 0 and g0 > Q('.4258') and g1/(6*d) < Q('.013'), "G tangent")
cap = (18*n1+72*b*b+6*b*r-r*r-C*g0)/(1-ell)
slope = (6*b-2*r+C*g1/(6*d))/(1-ell)
check(cap < Q('18.78') and slope < Q('2.24'), "d tangent")
check(5*144 < 27**2, "general feedback")
var = 5*Q('4.81')-Q('.344')**2
check(var == Q('23.931664') and var < Q('4.9')**2, "feedback")
total = Q('18.78')+(Q('4.81')-r*Q('.4258'))/2 + var/16
check(total<Q('22.52'), "joint feedback")
for a, t, b0, target in ((r, Q(1), Q('18.78'), Q('.184')),
                         (Q('.90645'), Q('.99675'), Q('22.52'), Q('.190'))):
    check(2*t*b0 > a*Q('2.24'), "monotone ratio")
    check(a*a > target*target*b0, "minimum distortion")
check(r+Q('.4258')/4==Q('.90645') and 1-Q('.013')/4==Q('.99675'),
      "numerator tangent")
print("PASS: global Cauchy bounds 27 and 4.9, response distortion > .184, "
      "and > .190 for active cancellation in the R112 window.")
