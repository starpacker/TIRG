"""Verify strict margins via rational bounds, with optional lattice diagnostic."""
from itertools import combinations,product
from fractions import Fraction as F
from math import isqrt,sqrt
import numpy as np
n=10**10
def lo(x):return F(isqrt(x*n*n),n)
def hi(x):return lo(x)+F(1,n)
assert (F(2151,100)-9)**2 > 81+24*F(355,113)
D=F(2151,600)
assert D/(16+D)<F(184,1000)
V=[v for v in product(range(-2,3),repeat=2) if sum(t*t for t in v) in [1,2,5,8]]
def sq(v):return sum(t*t for t in v)
print('J^2 K^2 max_d^2 lower_ratio (rounded down in ppm)')
for k,j in combinations([1,2,5,8],2):
 d=max(j+k-2*abs(u[0]*v[0]+u[1]*v[1]) for u in V for v in V if sq(u)==j and sq(v)==k)
 ratio=(lo(j)-hi(k))/hi(d)
 assert ratio>D/(16+D)
 print(j,k,d,ratio*10**6//1)
for R in [20,40,80,160]:
 # Loss counts with j=(2,2,0) and k=(1,2,0).
 i=np.arange(-R,R+1)
 x,y=np.meshgrid(i,i)
 z2=R**2-x*x-y*y
 z=np.floor(np.sqrt(np.maximum(z2,0))).astype(int)
 def length(u,v):
  b=R**2-(x-u)**2-(y-v)**2
  return np.where(b<0,0,2*np.floor(np.sqrt(np.maximum(b,0))).astype(int)+1)
 count=np.abs(np.minimum(length(2,2),length(0,0))-np.minimum(length(1,2),length(0,0))).sum()
 print('R',R,'symmetric difference/R^2',float(count)/R**2)
