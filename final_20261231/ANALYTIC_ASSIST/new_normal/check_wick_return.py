"""Deterministic rational checks for WICK_RETURN_ZH.md. No path samples."""
from fractions import Fraction as F
from math import factorial

lo, hi = F('.22'), F('.45')
amin, amax = F('.311'), F('.312')
assert amin**2 < F('.0972') < amax**2
e = F(1, 10**6)
nl, nu = 4*F('3.1415')/3, 4*F('3.1416')/3
assert nu*(1+e)**3 < F('4.2')
N = 2048
# Bounds for all R >= 1e6 by radial shells of the nearest-point cells.
den = 10**13
up = lambda f: 1 + int(den*f)
dn = lambda f: int(den*f)
sl = sh = s2h = gl = gh = 0
for j in range(N):
    a,b = F(j,N), F(j+1,N)
    ra,rb = max(a-e,0), min(b+e,1)
    w = nu*(b**3-a**3)
    v = nl*(min(b,1-e)**3-a**3)
    sl += dn(v/(hi+9*rb**2))
    sh += up(w/(lo+9*ra**2))
    s2h += up(w/(lo+9*ra**2)**2)
    gl += dn(v*ra**2/(hi+9*ra**2))
    gh += up(w*rb**2/(lo+9*rb**2))
tail = nu*((1+e)**3-1)
sl,sh,s2h,gl,gh = [F(x,den) for x in (sl,sh,s2h,gl,gh)]
sh += tail/lo
s2h += tail/lo**2
gh += tail/9
print("radial enclosures (display only)", *map(float,(sl,sh,s2h,gl,gh)))
s0,s1,g0,g1,b2 = map(F, ('.97','1.10','.415','.44','.64'))
assert sl>s0 and sh<s1 and s2h<b2 and gl>g0 and gh<g1
m0,m1=F('.6'),F('1.7')
assert 3*amin**2*g0**2/4 > lo**3
assert max(m*m/9+amax*g1/m for m in [m0,m1]) < hi
assert m0**2/18+s1/6-amin*g0/m0<0
assert m1**2/18+s0/6-amax*g1/m1>F('.234')
# Wick multiplicities of linear returns. One derivative and j contractions.
for n in (2,3):
    assert n*factorial(n) == {2:4,3:18}[n]
gamma = F('.02')
b,c,d = F('.284'),F('.078'),F('.312')
assert m1/6 <= b and amax-m0/6 < b and amax/4 <= c
fac=2*lo/(2*lo-gamma)
assert fac == F(22,21)
q=F('.70')
A=q*(lo-gamma)-fac*(2*b2*b*b+b2*s1/36)
B=fac*2*b2*b*d
C=9*q-fac*2*b2*c*(b+d)
assert A>0 and C>0 and 4*A*C>B**2
print("PASS: positive normal form, uniform weighted return norm < .70")

