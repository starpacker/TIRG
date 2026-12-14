from itertools import product
from collections import defaultdict
import math
import numpy as np
K={k:9*sum(i*i for i in k) for k in product(range(-3,4),repeat=3) if 0<sum(i*i for i in k)<=9}
q=lambda p:1+K[p]
d=122
def neg(x):return tuple(-i for i in x)
S=defaultdict(list)
for x,y in product(K,repeat=2):
 z=tuple(a+b for a,b in zip(x,y))
 S[z].append((x,y))
def w(x,y):return -9*sum(a*b for a,b in zip(x,y))
def k(x,y,u,v):
 s=tuple(a+b for a,b in zip(x,y))
 return (w(x,y)*w(u,v) if s in K or s==(0,0,0) else 0)-alpha*int(y==neg(x))*q(x)*q(u)
alpha=0
def build():
 tr=defaultdict(float)
 sq=0
 for s,L in S.items():
  for x,y in L:
   for u,v in S[neg(s)]:
    p=(k(x,y,u,v)+k(x,u,y,v)+k(x,v,y,u))/3
    sq+=p*p/(q(x)*q(y)*q(u)*q(v))
    if y==neg(x):tr[u]+=p/(q(x)*q(u))
 return 24*sq,72*sum(t*t for t in tr.values()),3*sum(tr.values())
alpha=build()[2]/(122*124)
print(alpha,build())
a,b,_=build()
print((a**.5*639**.25+b**.5*15**.25)**4/math.prod(range(122,138,2)))
