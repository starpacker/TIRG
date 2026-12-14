import numpy as np
from itertools import product
from scipy.integrate import quad
K=np.array([p for p in product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9])
def dot(i,j):return 9*(i*j).sum(-1)
def q(i):return 1+dot(i,i)+5/3
for j in range(3):
 a=np.array([1,j,0])
 p=K[dot(K-a,K-a)<=81]
 b=a-p
 qa=q(a);qp=q(p);qb=q(b)
 # stationary Gaussian Wick at g=0, third moment of -a,p,b forced by g
 m=2*(-dot(p,b)/(qp*qb)+dot(a,p)/(qa*qp)+dot(a,b)/(qa*qb))
 w=qa+qp+qb
 z=-dot(p,b)*m
 def gain(t):
  return 2*.02**2*quad(lambda u:np.exp(-2*qa*(t-u))*np.sum(z*(-np.expm1(-w*u))/w),0,t)[0]
 print(j,sum(z),gain(.048),gain(.064),gain(.064)-gain(.048))
for j in range(3):
 qa=q(np.array([1,j,0]))
 def bias(t):
  return -quad(lambda u:np.exp(-2*qa*(t-u))*(2.28/2.68*(-np.expm1(-2.68*u)))**2/qa,0,t)[0]
 print(j,bias(.048),bias(.064),bias(.064)-bias(.048))
