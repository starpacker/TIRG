from fractions import Fraction as Q
from math import comb
import numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
def prove(poly):
 # scale * 2**130 and common 60
 C=[[int(Q(float(x))*2**130) for x in row] for row in poly]
 assert all(Q(float(x))*2**130==k for a,b in zip(poly,C) for x,k in zip(a,b))
 def nz(v):return abs(v[0])>sum(abs(t) for t in v[1:])
 assert nz(list(zip(*C))[-1])
 steps=0
 for sign in (1,-1):
  for rev in (0,1):
   rows=[r[::-1] if rev else r for r in C]
   B=[[sum(60*comb(i,j)//comb(6,j)*r[j]*sign**j for j in range(i+1)) for r in rows] for i in range(7)]
   todo=[(B,0)]
   while todo:
    b,m=todo.pop()
    assert m<32
    steps+=1
    def fixed(c):
     return all(nz(v) and v[0]*c[0][0]>0 for v in c)
    if fixed(b) or fixed([[x-y for x,y in zip(r,s)] for r,s in zip(b[1:],b)]):continue
    a=[];h=[]
    for j in range(7):
     a.append([x*2**(6-j) for x in b[0]])
     h.append([x*2**(6-j) for x in b[-1]])
     b=[[x+y for x,y in zip(r,s)] for r,s in zip(b[1:],b)]
    todo.extend([(a,m+1),(h[::-1],m+1)])
 return steps
d=np.load(here/'poly.npz')
print([prove(c) for c in d['co']])
