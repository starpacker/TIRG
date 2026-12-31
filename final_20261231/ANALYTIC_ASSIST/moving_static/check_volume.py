"""Rational certificate for VOLUME_ZH. No physical integration or data."""
from fractions import Fraction as F
from math import isqrt, comb

S = 10**13


def root(q):
    """Outward rounding for a nonnegative square root."""
    assert q >= 0
    q = F(q)
    z = isqrt((q.numerator*S*S)//q.denominator)
    return F(z+1, S)


def mult(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            out[i+j] += u*v
    return out


def add(*parts):
    out = [F(0)]*max(map(len,parts))
    for p in parts:
        for j,v in enumerate(p):
            out[j] += v
    return out


def upper(poly, val, mesh=40):
    """Bernstein coefficients after restriction to each mesh interval."""
    n = len(poly)-1
    for r in range(mesh):
        powers=[sum(poly[j]*F(comb(j,k)*r**(j-k),mesh**j)
                    for j in range(k,n+1)) for k in range(n+1)]
        for i in range(n+1):
            assert sum(powers[k]*F(comb(i,k),comb(n,k)) for k in range(i+1)) < val


# Spatial autocorrelation and its two dilations.
p = [1,0,F(-7,4),F(35,32),0,F(-7,64),0,F(3,512)]
p = list(map(F,p))
j = [a*2**i for i,a in enumerate(p)]
dj = [0]+j[1:]
upper([0]+j,F('.180'))
upper(mult(dj,dj)[2:],F('2.317'))
upper(add(mult(dj,dj), mult(j, [0]+[-2*a for a in p[1:]]))[2:],F('3.546'))
# The same polynomial at 1,sqrt(2),sqrt(3) controls aliasing.
def corr(n):
    return 1-F(7*n,4)+root(F(n))*(F(35*n,32)-F(7*n*n,64)+F(3*n**3,512))
assert F('1.001')*(1+6*corr(1)+12*corr(2)+8*corr(3)) < 3
# Finite R. Use 3.1415 < pi < 3.1416.
e = F(1,10**6)
nl, nh = 4*F('3.1415')/3, 4*F('3.1416')/3
assert nl*(1-e)**3 > F('4.18') and nh*(1+e)**3 < F('4.2')
assert (1+e)**3 <= F('1.001')
for a in (1,2):
    al,ah = 2*nl/(5*a**3),2*nh/(5*a**3)
    bl,bh = 8*nl/(35*a**3),8*nh/(35*a**3)
    vol = nh*(F(1,a)+e)**3
    da,db = 2*a*e*vol,4*a*e*vol
    err = (2*a*e*(2*ah+da)+db)/(bl-db)
    shell = nh*((F(1,a)+e)**3-(F(1,a)-e)**3)
    diff = 4*a*(2*e*nh/a+2*a*shell)
    err2 = (diff/2+F(7*a*a,4)*db)/(bl-db)
    assert err < F('.00003')*a
    assert err2 < (F('.00016') if a==1 else F('.00125'))
    if a==1:
        assert (al-da)**2 > F('.836')**2*vol*(bh+db)
        assert bh/3+6*e*vol < F('.334')*(bl-db)
assert F('1.001')*(1+6*corr(1)+12*corr(2)+8*corr(3)+26*F('.00003')) < 3
assert F('2.317')+2*F('.00125') < F('2.32')
assert F('.180')+F('.00006') < F('.181')
assert F('3.546')+2*F('.00125')+F('3.5')*F('.00006')+2*F('.00016') < F('3.55')
assert F('.836')**2 < F(7,10)
assert F('.334') > F(1,3)
print("PASS; inequalities (8) and (9) of EXPLICIT_ZH hold for R >= 1000000")
