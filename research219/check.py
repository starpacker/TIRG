from fractions import Fraction as F
from math import comb
K=64
overlap=16
print('skeleton',F(4*(K*K-overlap**2),32))
print('area',F(2*(K-overlap)*4*comb(4,2),4))
assert F(4*(K*K-overlap**2),32)==480
assert F(2*(K-overlap)*4*comb(4,2),4)==576
import numpy as np
from itertools import permutations
r=np.random.default_rng(219)
X=r.normal(size=(4,7))
D=r.normal(size=(7,7))
C=(D-D.T)/2
a=[];b=[]
for p in permutations(range(4)):
 Z=X[list(p)]
 a.append(np.tril(Z@D@Z.T,-1).sum())
 b.append(np.tril(Z@C@Z.T,-1).sum())
assert abs(np.mean(b))<1e-13 and np.ptp(np.subtract(a,b))<1e-13
print('antisymmetric separation',np.ptp(np.subtract(a,b)))
