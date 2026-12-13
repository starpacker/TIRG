from core import *
import numpy as np
# 1d telescoped lattice certificate in 30 sensor-noise coordinates
def alias(h,k,s=102):
 assert k%2==0
 return 30*103*4*30*factorial(k)*(4*h/(2*Q('3.14')))**k*(s+3+k)**(k//2)
for t,k in [('.01',20),('.005',24),('.004',30),('.003',38),('.002',52)]:
 print(t,k,float(alias(Q(t),k)))
assert alias(Q('.002'),52)<Q('2e-20')
a=np.load('steady/anchor.npz')
assert all(F*Q(float(v))>Q(1,135) for F,v in zip((10,19,46),a['var']))
assert 650*2*135<420**2
# h<=.01. Poisson for unit Gaussian and integration tails
assert Q(2)*Q('2.71828')**(-1000)<Q('1e-100')
assert (1+Q('1e-99'))**30<Q('1.001')
assert 103*30*4*Q('2.71828')**(-72)<Q('1e-26')
print('grid counts',2*433*500+1,'per axis')
