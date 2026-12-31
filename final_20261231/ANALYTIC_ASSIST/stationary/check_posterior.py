"""Exact polynomial check for POSTERIOR_ZH.md (requires sympy)."""
from sympy import Rational as Q, expand, symbols

d, C, m, k, a, h = symbols("d C m Kd a Km")
Z = d**2 - C + Q(3, 2)*m*d
raw = (3*m**2*d**2 + 3*m*d**3 + d**4)/18 - a*h*d**2 - a*k*d**2/2
squares = (-9*a**2*k**2/2 + C**2/18 - a*h*C
           + (Z - 9*a*k/2)**2/18 + (m*d + 9*a*k)**2/24)
# Every term on the RHS below has zero conditional mean.
orthogonal = (a*h - C/9)*(d**2 - C) - C*m*d/6 + C*a*k/2
assert expand(squares - raw - orthogonal) == 0
assert 9 - Q(9, 2)*3*Q(18, 100)**2 > 8
print("PASS posterior signed squares modulo conditional centering")
