"""Scalar KS verification from raw moments, plus exact powers in the vector argument."""
import sympy as sy
from fractions import Fraction as F
x=sy.Symbol('x')
q=sy.Symbol('q')
m=[1]+list(sy.symbols('m1:5'))
a=[0]+list(sy.symbols('a1:5'))
f=list(sy.symbols('f0:4'))
mu=m[1]
c=m[2]-mu**2
z=(x-mu)**2-c
def avg(poly,seq):
    return sum(t*seq[i[0]] for i,t in sy.Poly(poly,x).terms())
def drift(P):
    return sy.expand(sum(sy.diff(P,m[i])*(i*f[i-1]+(i*(i-1)*q*m[i-2]/2 if i>=2 else 0))
        +sum(sy.diff(P,m[i],m[j])*a[i]*a[j]/2 for j in range(1,5)) for i in range(1,5)))
A=a[2]-2*mu*a[1]
exact=drift(avg(z**2,m))
proposed=4*(avg(z*(x-mu),f)-f[0]*avg(z*(x-mu),m))+4*c*(q+a[1]**2)-A**2-4*a[1]*avg(z*(x-mu),a)
assert sy.expand(exact-proposed)==0
assert sy.expand(drift(m[4]-m[2]**2)-(4*(f[3]-m[2]*f[1])+4*q*m[2]-a[2]**2))==0
assert sy.expand(drift(c)-(2*(f[1]-mu*f[0])+q-a[1]**2))==0
print('PASS scalar raw-to-centered KS: variance h, trace, variance centered quadratic')
# exponent bookkeeping
noise=F(-3); n=2; T=F(-3); tr=T+n; gvar=-1; G=tr
h=-3; Fvar=F(-2); Vc=F(-4)
ah=max(F(h),noise,(h+Fvar)/2)
ac=max(Vc,(Vc-2)/2,noise+tr,T+G,(-noise+T-5+G)/2)
eng=2+max(ah,ac)
assert (ah,ac,eng)==(F(-5,2),-3,F(-1,2))
print('PASS powers integrated ah^2, ac^2, engineering gain:',ah,ac,eng)
print('No integration or filtering data. Vector proof and conditional hypotheses remain analytic.')
