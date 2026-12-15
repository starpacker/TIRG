"""Noncommutative degree-four interpolation on five frames. Exact weights."""
from fractions import Fraction as Q
from math import factorial,comb
from itertools import product
from collections import defaultdict
import numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parent
h=.004
g=.02
def add(*terms):
 out=defaultdict(Q)
 for a in terms:
  for k,v in a.items():out[k]+=v
 return {k:v for k,v in out.items() if v}
def scale(x,a):return {k:x*v for k,v in a.items()}
def mul(*args):
 if len(args)==1:return args[0]
 a,b=args[:2]
 z=defaultdict(Q)
 for k,x in a.items():
  for j,y in b.items():
   if (k+j).count(-1)<=4:z[k+j]+=x*y
 return mul(add(z),*args[2:])
def comm(a,b):return add(mul(a,b),scale(-1,mul(b,a)))
one={():Q(1)}
def token(i):return {(i,):Q(1)}
def function(f):return {(-1,)*k:f(k) for k in range(5) if f(k)}
log=function(lambda k:Q((-1)**(k-1),k) if k else Q(0))
def exp(x):return function(lambda k:Q(x**k,factorial(k)))
def shift(n):return function(lambda k:Q(comb(n,k)))
def substitute(pol,x):
 z=defaultdict(Q)
 for word,w in pol.items():
  for key,c in mul(one,*[x if i==-1 else token(i) for i in word]).items():z[key]+=w*c
 return {k:v for k,v in z.items() if v}
def core(L,i,j,k,kind):
 D=lambda r:comm(L,token(r))
 C=comm(D(i),D(j))
 if kind=='triple':return comm(D(k),C)
 f=token(k) if kind=='power' else mul(token(1),token(3))
 return scale(Q(1,2),add(mul(f,C),mul(C,f)))
def weights(i,j,k,kind):
 n=4 if kind=='hidden' else 3
 z=mul(shift(2),core(log,i,j,k,kind),shift(2))
 # Exact identity modulo five letters L with all multiplication tokens in place.
 assert substitute(z,add(exp(1),scale(-1,one)))==mul(exp(2),core(token(-1),i,j,k,kind),exp(2))
 # Delta=P-I. End padding is implicit for a stochastic kernel.
 z=substitute(z,add(token(-1),scale(-1,one)))
 out=defaultdict(Q)
 for word,c in z.items():
  key=tuple(word[:word.index(r)].count(-1) for r in range(n))
  out[key]+=c
 out={k:v for k,v in out.items() if v}
 assert all(out[tuple(4-x for x in key)]==-v for key,v in out.items())
 a=np.zeros((5,)*n)
 for key,v in out.items():a[key]=float(v)
 return a.ravel()
def rows():
 for kind in ['power','triple']:
  for i in range(3):
   yield kind+str(i),weights((i+1)%3,(i+2)%3,i,kind)
 yield 'hidden',weights(0,2,None,'hidden')
if __name__=='__main__':
 a=dict(rows())
 for label,r in a.items():print(label,'support',np.count_nonzero(r),'l1',abs(r).sum())
 np.testing.assert_allclose(a['triple0']+a['triple1']+a['triple2'],0,atol=1e-14)
 np.savez(here/'stencil.npz',**a)
