"""Rational shell certificate. Only deterministic inequalities are evaluated."""
from fractions import Fraction as F
from math import isqrt

b=F('.234')
a2=F('.0972')
r0=F('1.04')
c=F('1.4')
j0=(b*b+a2/2)/2
assert j0*54<F('2.8')
S=10**9
N=192

def shell_test(k):
    w=9*k+r0/6
    h=F('1.4')
    j=j0-h/54
    Q=(F('12.5')-4*h)/36+4*a2*k*F('.5')/3+(h/9+4*a2*k*j/3)/(k*c)
    v=w*w+Q
    om=F(1+isqrt((v.numerator*10**12)//v.denominator),10**6)
    d=F(int(10**6*2/(w+om)),10**6)
    assert om>0 and d>0
    return d,om

# Integral in radial frequency x. The factor x^2 cancels 1/k at zero.
cases=[(r,h) for r in (r0,F(12)) for h in (F(0),F('2.8'))]
res=[0]*len(cases)
for i in range(1,N):
    a,bx=F(i,N),F(i+1,N)
    d,o=shell_test(((a+bx)/2)**2)
    def power(j):
        return (bx**(j+1)-a**(j+1))/(j+1)
    p0,p2,p4,p6=map(power,[0,2,4,6])
    for m,(r,h) in enumerate(cases):
        j=j0-h/54
        u=o+r/6
        const=(F('12.5')+F('3.5')*(r-r0)-4*h)/36+4*a2*j/(3*c)
        integ=2*d*p2-d*d/(4*o)*((u*u+const)*p2+(18*u+2*a2/3)*p4+81*p6+h*p0/(9*c))
        res[m]+=(integ.numerator*S)//integ.denominator

for (r,h),num in zip(cases,res):
    j=j0-h/54
    assert num>0
    zA=4*F('3.1415')*F(num,S)-c*j
    gap=F(2,3)*(zA+r/2-6*b)
    print('r,H,mean-square guard above 6 beta:',float(r),float(h),float(gap))
    assert gap>F('.0426')
print('PASS: common-noise secant gap > .04 on the full mass range')
