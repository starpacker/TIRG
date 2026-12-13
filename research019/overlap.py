from pathlib import Path
from fractions import Fraction as F
import numpy as np
from math import factorial
a=np.load(Path(__file__).resolve().parents[1]/'out/steady/anchor.npz')
u=np.concatenate([a['films'],a['films'][:,::-1]])
v=a['var']
def d(i,j):
 return sum(2*(F(f(u[i,k,l]))-F(f(u[j,k,l])))**2/F(v[l])
   for f in (np.real,np.imag) for k in range(5) for l in range(3))
D=min(d(i,j) for i in range(16) for j in range(i))
assert D>645
# e^(D/8) > e^80 > partial series
b=1/sum(F(80**k,factorial(k)) for k in range(201))
print('distance lower',645,'affinity upper',float(b),'flow upper',float(15*b/16))
print('posterior variance upper',float(15*b))
for k in range(2,9,2):print(k,float(k*(k-1)*15*b/2))
assert 28*15*b<F('8e-33')
