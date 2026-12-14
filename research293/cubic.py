from pathlib import Path
import itertools,numpy as np
from fractions import Fraction as F
S={v for v in itertools.product(range(-3,4),repeat=3) if sum(i*i for i in v)<=9}
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def term(x,y,z):
 return -9*dot(x,y)*(1+9*dot(z,z)-1000)
V=0
for i,j in itertools.product(S,repeat=2):
 k=tuple(-a-b for a,b in zip(i,j))
 if k in S:V+=(term(i,j,k)+term(j,k,i)+term(k,i,j))**2
v=F(6*V,3000**2*100**2*500**3)
print(v,float(v)**.5)
data=np.load(Path(__file__).with_name('data.npy'))
print(np.quantile(np.sqrt(data[:,4]*float(v)),[0,.1,.5,.9,1]))
