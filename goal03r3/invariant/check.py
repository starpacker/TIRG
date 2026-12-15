"""Exact comparisons. Decimal displays are diagnostics only."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import factorial
from pathlib import Path
import numpy as np
K={i:9*sum(x*x for x in i) for i in product(range(-3,4),repeat=3) if sum(x*x for x in i)<=9}
a,d=F("2.6701"),F("2.6702")
assert len(K)==123 and sum(K.values())==6372
assert sum(1/(a+i) for i in K.values())>2*(a-1)
assert sum(1/(d+i) for i in K.values())<2*(d-1)
M=10**12
C={k:-(-M//(a+i)) for k,i in K.items()}
A=defaultdict(int)
for k,i in C.items():
 for t,j in C.items():A[tuple(u+v for u,v in zip(k,t))]+=i*j
B={k:sum(A.get(tuple(u-v for u,v in zip(k,t)),0)*j for t,j in C.items()) for k in C}
s40=sum(i*i for i in A.values())**2
s31=sum(i*i*B[k]**2 for k,i in C.items())
s22=sum(i**4 for i in A.values())
z4=(3*F(s40,576)+6*F(s31,36)+3*F(s22,16)+3*F(s22,4))/M**8
w=(d-1)**2
c=(sum(w**i/factorial(i) for i in range(2,31))+2*w**31/factorial(31))/w**2
print("E Z^4 upper, c, passive P>=5 upper",float(z4),float(c),float(c*c*z4)**.5)
assert c*c*z4<F('.200')**2
# Active Fisher, E(R^7), E(A^7) via radial bounds and research154.
r=F('15.321')
J=6495+F('61.5')*r-2*(6372+123*a)+6372/F('.9676')+(2*d-1-1/F('.9676'))*130+d*d*r
assert 123/F('.9514')<130
print('J',float(J))
assert J<1162 and (8*133)<33**2
u=F('1.278')
assert 175**7*(sum(u**i/factorial(i) for i in range(31))+2*u**31/factorial(31))<211**7
assert 211+d*33<300
# Nonnegative upper coefficients of degree 7 Mehler diagonal.
from math import comb, prod
T=sum(prod(F(123,2)+i for i in range(k))/factorial(k)*comb(6-2*k,6-2*k+1-j)*F(300**j,factorial(j))
 for k in range(4) for j in range(1,8-2*k) if j%2)
b=np.load(Path(__file__).resolve().parents[2]/'goal03r3/projected/gram.npz')
p=b['p']
rate=np.array(list(K.values()))[p].sum(1)
assert p.shape==(3892,8)
print('min max K sum',rate.min(),rate.max(),'T',float(T))
print('uniform multiplier',float(J*T/(8*a+int(rate.min())))**.5)
print('best single orbit multiplier',float(J*T/(8*a+int(rate.max())))**.5)
assert J*T < 23643000**2*(8*a+int(rate.min()))
assert J*T > 12625000**2*(8*a+int(rate.max()))
