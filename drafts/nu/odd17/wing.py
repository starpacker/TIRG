"""Exact constant bounds on conditional information discarded before the camera.
E exponential brackets by factorial series. No fitted moments."""
from fractions import Fraction as F
from math import factorial
from itertools import product
from math import isqrt
def root(x):
 return F(isqrt(x.numerator*10**40//x.denominator),10**20)
def upper(x):return root(x)+F(1,10**20)
def exp(x):
 assert 0<=x<50
 l=sum(x**j/factorial(j) for j in range(181))
 return l,l+2*x**181/factorial(181)
qs=[1+9*sum(x*x for x in v) for v in product(range(-3,4),repeat=3) if sum(x*x for x in v)<=9]
assert len(qs)==123
T=sum(F(1,q) for q in qs)
mu0=sum((q-1)/(q+T/2) for q in qs)**2/10**7
m=F('.001883');mu=F('.001276');v=F('2.574e-7');w=F('3.153e-6')
assert mu0>mu
n=48;l=16;a=F('.00035');B=F('.92')
# Gibbs lower-tail upper using exactly 122 degrees
r=upper(10**7*a)/F('1.8')
p=exp(T*T/8)[1]*r**61/factorial(61)/(1-r/62)/exp(r)[0]
assert p<F('.000067')
pL=(n**4*w**2)/(B-n*m)**4
# Y48 using the established inductive bounds
Y=F(0)
for j in range(n):
 X=2*m*j
 Y+=12*(m*X+upper(v*(Y-X*X))+m*m+v)
assert Y<F('.15')
base=(1-F('.816'))*2*n*mu
def loss(x):
 return 2*upper(Y*x)
weak=(base-loss(p))*2*l*a
weighted=base-loss(p+2*pL)
# min z' = 2/3^(3/4)
assert F(87,100)**4*27<16
remainder=root(weighted)-n*upper(v)
assert remainder>0
factor=1-1/exp(l*a)[0]
finite=F('.87')**2/exp(B)[1]*remainder**2*factor/5
print('mu lower, p, pL, Y48',*[float(t) for t in (mu0,p,pL,Y)])
print('base, weak, weighted, remainder, factor, finite',*[float(t) for t in (base,weak,weighted,remainder,factor,finite)])
assert weak>F('.000183') and finite>F('.0000018')
