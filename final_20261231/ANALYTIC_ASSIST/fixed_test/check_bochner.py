"""Rational inequalities for BOCHNER_UPPER_ZH.md. No simulation or physical quadrature."""
from fractions import Fraction as Q


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


# Geometric constants in (5).
pi0, pi1 = Q('3.14159'), Q('3.14160')
delta = Q('.01445')
B, P = Q('1.6718'), Q('1.0477')
check((60*delta)**2 > Q(3, 4) and Q('.867')**2 > Q(3, 4), "cube half diagonal")
check(4*pi0*(1-delta)**3/3 > 4 and 4*pi1*(1+delta)**3/3 < Q('4.38'), "n")
shell = 4*pi1*((1+2*delta)**3-(1-2*delta)**3)/3
check(Q('3.464')**2 < 12, "sqrt(12)")
check(8*pi0/15 - shell*(1+delta)/(60*Q('3.464')) > B, "weighted k")
check(pi1/3 + Q('1.867')*2*pi1*(1+delta)**2/(8*60**2) + delta/60**3 < P,
      "weighted sqrt k")

L = Q('.544')
n0, n1 = Q(4), Q('4.38')
b0, b1 = Q('.15625'), Q('.234')
a2 = Q('.0972')
C = 162 - 243*a2/4
check(Q('.311')**2 < a2 < Q('.312')**2, "drive")
check((9+L+b0)*n0 > 18*B and C/(9+L+b0)<18, "n monotonicity")
check(4*b0 > L and (9+L+b0)/n1-9*B/n1**2 > 1, "beta and j")
check(36*(b0+2*L) > 44 and 18*n1 + 72*b1*b1 < 83 and -44+83/4<0,
      "W derivative")
check((9+L+b1)*(n0+P)>18*B, "G lower bound increasing")
check(3*b0-3*L >= -Q('1.16325'), "coefficient lower bound")
worst = 100
off = 100
for i in range(19):
    u, w = 4 + Q(i, 50), 4 + Q(i+1, 50)
    k = 1-B/w
    lowG = (u-P)**2/((9+L+b1)*u-9*B)
    cross = Q('.311')*(2*lowG - Q('1.16325')*(k-Q('.0324')*k*k))
    off = min(off, cross)
    check(cross > Q('.017'), "Bochner cross")
    for j in range(78):
        lo, hi = max(b0,Q(156+j,1000)), Q(157+j,1000)
        A = 6*L+12*lo
        J = (9+L+hi)/u-9*B/u**2
        g = (w-P)**2/((9+L+hi)*w-9*B)
        d = Q(3,2)*(18*w+36*(2*hi*hi-hi*L-L*L)-C*g)
        margin = 4*A*max(0,1-Q(3,2)*d/A**2)**2 - d*J
        if d >= 0:
            worst = min(worst, margin)
            check(margin>0, "moment rectangle")

# Trial vector upper bounds in §4.
A, H = Q('6.1'), Q(160)
check(6*L+12*b1 < A and Q(3,2)*(18*n1+18*b1*A) < H, "moments")
check(1-B/n1<Q('.62') and n1*(9*Q('.62')+L+b1)<28, "mean K")
check(9*a2*H<144 and 12*14+28==14**2, "drift norm")
check(3*n1*(81+H/36+4*a2*A)<35**2, "Db")
check(Q('2.47')**2>A and n1*(Q('2.47')/3+2*Q('.312')*Q('.62'))<Q('5.4'),
      "Laplacian")
c, eta = Q('.53'), Q('.017')/13200
check(max(9*b1,Q('1.16325'))/n0<c, "c bound")
check((Q('2.47')+c*14)/Q('.925')<11, "v")
check(Q('2.1')**2>n1 and (Q('2.1')+c*35)**2<430, "derivative")
check(430/Q('.925')+11*(28+18*Q('2.47')+12+c*Q('5.4'))<1450, "B_r")
check(54*a2/Q('.0648')-9*Q('2.85')+3*b1<57, "B_s")
check(430+4*1450+(57+b1)*11**2<13200, "trial bound")
check(Q('.017')**2/13200/(1+11*eta)**2>Q('2.18e-8'), "strict correction")
print("PASS: 1482 rational rectangles, minimum margin %.7f, cross > %.7f, "
      "full Bochner correction > 2.18e-8." % (float(worst), float(off)))
