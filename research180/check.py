from fractions import Fraction as Q
from math import factorial
import numpy as np
from pathlib import Path
v=np.load(Path(__file__).resolve().parents[1]/'out/steady/anchor.npz')['var']
print(v)
assert .0002<v[2]<.00025
k=4*10**12
n=6*10**11
R=706
alpha=Q(1,10**11)
def expmin(x):return sum(Q(x)**j/factorial(j) for j in range(180))
assert (k+1)*alpha/4000<Q('.011')
assert (alpha*3*R)**2<Q('1e-14')
assert (2*2118**2)*2500<3*10**10
assert Q('.0002')*R**4>1000
assert expmin(42)>32/(alpha*R)**2
assert expmin(40)>3+Q(18,9-Q('.022'))/(alpha*R)**2
assert 2*(k*42+2*n*40+1000)<433*10**12
assert (k+2*n)*alpha<53
assert Q(1,10**6)*(3*R)**6>8*10**13
assert Q('.001')*Q('.88')**6*(3*R)**6/256>8*10**13
assert Q('.836')*k>Q(770**6,64000)+3*10**10
assert expmin(8)>32*36

for x in range(848,2118,15):
 a=Q('1.261')+Q('.0044')*(x+15-848)
 assert a*k-Q(x**6,64000)+Q('.318')*x**4<-100
assert 2*(1+Q('1e-13'))*Q(848**2,R**2)-1<1+Q('1.261')**2/2+Q('1.261')**4/24
assert 4/(848**2-R**2)<.0044**2
print('ok')
