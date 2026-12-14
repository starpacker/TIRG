from fractions import Fraction as R
from itertools import product
from collections import Counter
from functools import lru_cache
from math import prod
def t(p):return sum(x*x for x in p)
K={p for p in product(range(-9,10,3),repeat=3) if 0<t(p)<=81}
@lru_cache(None)
def B(p,q):
 a,b=t(p),t(q)
 f=-sum(x*y for x,y in zip(p,q))
 c=a+b-2*f
 if c>81:return 0,0
 return f,f-(R(2*(a*b-f*f),a+b+c) if c else 0)
def dot(u,v):return (3*u[0]*v[0]+u[1]*v[1])*R(1,4)
H=L=R(0)
for p,n in Counter(tuple(sorted(map(abs,p))) for p in K).items():
 w=32*(1+t(p))-256
 m=R(0)
 for a in K:
  pa=B(p,a)
  m+=2*dot(pa,pa)/(1+t(a))
  for b in K:
   c=tuple(-x-y-z for x,y,z in zip(p,a,b))
   if c not in K:continue
   g=2*(dot(pa,B(b,c))+dot(B(p,b),B(a,c))+dot(B(p,c),B(a,b)))
   H+=n*g*g/(w*(1+t(a))*(1+t(b))*(1+t(c)))
 L+=n*m*m/(w*(1+t(p)))
print(float(L),float(H),float(L+H/2))
assert L+H/2<39613
from mpmath import iv
iv.dps=32
D=iv.mpf(1875)-iv.mpf('.441')*(iv.sqrt(340)+iv.sqrt(244))**2-2*(iv.mpf('3.76')*244+122)*iv.sqrt(iv.mpf('.441')*9/64)
assert D>840
v=(4392+4*39613/D+iv.mpf('.228'))*16/2500000
print(D,v)
assert v<iv.mpf('.029310')
