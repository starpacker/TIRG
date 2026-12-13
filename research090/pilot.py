import numpy as np
from itertools import product
K=np.array([i for i in product(range(-3,4),repeat=3) if sum(x*x for x in i)<=9])
def t(x):return (x*x).sum(-1)
def f(x):
 a=t(x)
 return np.where(a<=9,a,0)
data=[]
for d in product(range(7),repeat=3):
 if sorted(d)!=list(d) or t(np.array(d))>36:continue
 x=K[t(d-K)<=9];y=d-x
 if not len(x):continue
 T=(t(x)+t(y))/2
 U=(f(x[:,None]-x)+f(x[:,None]-y))/2
 A=f(np.array(d))
 data.append((d,T,U,A,t(x)*t(y)))
def bound(alpha,beta,shift=.00001):
 top=[]
 for d,T,U,A,m in data:
  D=np.sqrt(T+shift)
  M=A+(U-A)*np.where(m[:,None]*m,alpha,beta)
  top.append((np.linalg.eigvalsh(M/D[:,None]/D)[-1],d))
 return max(top)
for a in np.arange(.4,1.81,.1):print(round(a,2),bound(a,0))
