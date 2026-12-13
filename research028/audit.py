from pathlib import Path
from fractions import Fraction as F
from math import factorial
import numpy as np,time,sys
here=Path(__file__).resolve().parent
def legendre(x,n):
 a,b=F(1),x
 for j in range(2,n+1):a,b=b,((2*j-1)*x*b-(j-1)*a)/j
 return a,b
def nodes(n):
 t,w=np.polynomial.legendre.leggauss(n)
 r=F(1,10**15)
 last=-1
 for x,u in zip(t,w):
  x=F(x);u=F(u)
  assert last<x-r<x+r<1
  last=x+r
  assert legendre(x-r,n)[1]*legendre(x+r,n)[1]<0
  # weight 2(1-x*x)/(n P_{n-1}(x))^2, Markov derivative bound 
  P=abs(legendre(x,n)[0])
  e=(n-1)**2*r
  assert P>e and abs(x)>r
  low=2*(1-(abs(x)+r)**2)/(n*(P+e))**2
  high=2*(1-(abs(x)-r)**2)/(n*(P-e))**2
  assert u*(1-F('1e-9'))<low<=high<u*(1+F('1e-9'))
 return t,w
def ex(x):
 assert np.min(x)>-80 and np.max(x)<80
 z=x/1024
 p=1/factorial(7)
 for j in range(6,-1,-1):p=p*z+1/factorial(j)
 for _ in range(10):p*=p
 return p
def audit():
 src=(here/'screen.py').read_text().split("if __name__==")[0]
 pairs=[('np.polynomial.legendre.leggauss(n)','nodes(n)'),
 ('np.exp(-H)','ex(-H)'),
 ('np.exp(-z[\'H\'][0,0])','1.0'),
 ("np.exp(-p(x,z['H'][0]))","ex(-p(x,z['H'][0])+z['H'][0,0])"),
 ('L+=np.log(-np.expm1(A))','reject=1-ex(A)'),
 ('np.exp(','ex('),
 ('for side in (0,1):','if not flag:mat*=reject\n    for side in (0,1):'),
 ('mass[side,k]+=np.log(c)','assert np.min(new)>1e-160 and np.max(new)<1e160'),
 ('out[side,k]=new/c','out[side,k]=new*16')]
 src=src[:src.index(' diff=logsumexp')]
 for a,b in pairs:
  if a=='np.exp(-H)':continue
  assert a in src,a
  src=src.replace(a,b)
 src+=' print("weights",i,W.sum(axis=(2,3)).tolist(),flush=True)\n'
 ns=dict(__file__=str(here/'screen.py'),nodes=nodes,ex=ex,start=time.time())
 exec(src,ns)
 np.seterr(all='raise')
 for i in sys.argv[1:]:ns['trial'](int(i),26)
if __name__=='__main__':audit()
