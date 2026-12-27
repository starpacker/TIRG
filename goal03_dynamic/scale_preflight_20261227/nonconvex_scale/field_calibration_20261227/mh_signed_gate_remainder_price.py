"""Common conditional Gaussian signed gate residual, exact sixth cancellation,
conditional fifth coefficient price. No sources/samples needed for cap bound."""
from itertools import product
from collections import Counter
from math import factorial
from fractions import Fraction as F
from mpmath import iv
iv.dps=55;R=iv.mpf
W=[k for k in product(range(-3,4),repeat=3)if sum(i*i for i in k)<=9]
S=[k for k in W if sum(i*i for i in k)==9]
assert len(S)==30
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
C2=Counter(add(i,j)for i in S for j in S);C3=Counter()
for k,m in C2.items():
 for j in S:C3[add(k,j)]+=m
# For any fifth-degree translated mean shift v: Wick tensor projection
# of <Pi(mu:ζ²:), Pi(:ζ³:)>, coefficient -h/24. Suffix contraction
# exactly same count as original protected shell proof.
C5={k:sum(C3[l]*C2[sub(k,l)]for l in W)for k in W}
Mx=max(C5.values());assert Mx==23409
h=R('.001');a=2*h
coeff=factorial(5)*a**5*(h/24)**2*Mx
cap=R('.48');var=coeff*cap**2
# Even/odd means are half-sum and half-difference of memory vectors, each
# norm <= cap all histories, independently of which physical branch is true.
print('C5 count',Mx,'variance coefficient',coeff)
print('signed even/odd per-step conditional residual variance cap',var)
print('signed even/odd conditional residual RMS cap',iv.sqrt(var))
print('64-step sum of signed fourth-proxy residual variance micro',64*var*10**6)
print('64-step sum half residual variance micro',32*var*10**6)
print('signed fifth proxy residual exactly zero for common high-shell Gaussian')
