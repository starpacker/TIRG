"""Formal coefficient checks for ZERO_CURRENT_ZH. No SDE or sampling."""
from fractions import Fraction as Q


def check(b, name):
    if not b:
        raise ArithmeticError(name)


# q direction in -(X+q)^3/18. The gradient wrt X is -(X+q)^2/6;
# its q derivative is -(X+q)/3.  The active term <X,KX> has Hessian 2K.
check(3*Q(-1,18)==-Q(1,6) and 6*Q(-1,18)==-Q(1,3),'B derivatives')
check(Q(2,3)/2+Q(1,3)/8 == Q(3,8),'interpolation')
check(Q(4,3)*Q(3,2)==Q(2) and Q(1,2)+Q(3,2)==2,'volume exponents')
# Terms after expanding E[(B-D S0)(B LB + D |dB|^2 + 2aD Y)].
# Basis: D E[B|dB|²], D² E[<dB,dB'>], aD E[B Y], aD² E G.
# B²LB = -2D B |dB|² in the stationary mean.
drift = (-2+1, 0, 2, 0)
# d0(B LB) = B' LB + B L B' + B <d0 b,dB>,
# with d0 b=dB-2aKX and E[B' LB+B L B']=-2D E<dB,dB'>.
from_drift = (1, -2, -2, 0)
from_square = (0, 2, 0, 0)
from_curl = (0, 0, 0, Q(-2,3))
s = [sum(v) for v in zip(drift,from_drift,from_square,from_curl)]
check(s==[0,0,0,Q(-2,3)] and 2*s[3]==Q(-4,3),'current sign')
print('PASS: zero-mode current, drift, field-score and signed lag-derivative terms.')
