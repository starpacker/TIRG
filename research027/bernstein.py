from survey import movie
from fractions import Fraction as F
from math import comb,factorial
import numpy as np
p=F(9,20)
def shift(a):
 c=np.full((7,7),F(0),dtype=object)
 for (i,j),v in np.ndenumerate(a):
  if v:
   assert i+j<=6
   for k in range(j+1):c[i+j-k,k]+=F(v)*comb(j,k)
 return c
def matrix(R):
 return np.array([[sum(F(comb(j,k)*comb(i,k)*2**k*(-1)**(j-k),comb(6,k)) for k in range(min(i,j)+1))*R**j for j in range(7)] for i in range(7)],object)
def split(t):
 u=t.copy()
 a=[];b=[]
 while len(u):
  a.append(u[0]);b.append(u[-1])
  u=(u[:-1]+u[1:])/2
 return np.array(a),np.array(b[::-1])
def verify(t,n=0):
 if t.max()<-F(1,1000):return 1,t.max()
 assert n<16
 results=[verify(v.T,n+1) for v in split(t)]
 return sum(x[0] for x in results),max(x[1] for x in results)
def exp_lower(x):return sum(x**i/factorial(i) for i in range(120))
if __name__=='__main__':
 X=matrix(F(3));Y=matrix(p)
 nr=0
 for i in range(8):
  z=movie(i)
  for j in np.flatnonzero(~z['take']):
   nr+=1
   c=shift(z['A'][j])
   leaves,bound=verify(X@c@Y.T)
   outer=sum(abs(v)*3**a*(p if b<2 else 6)**(b-2) for (a,b),v in np.ndenumerate(c))
   assert outer<7
   q=shift(z['L'][j]);s=shift(z['S'][j])
   assert q[0,2]==-250 and not q[1:,2].any() and not q[:,3:].any() and not s[:,2:].any()
   lin=sum((abs(q[k,1])+abs(s[k,1]))*3**k for k in range(7))
   assert lin<9
   print(i,j,leaves,float(bound),float(outer),float(lin))
 assert nr==51
 tail=1/(223*p*exp_lower(223*p*p))
 # exp(-.76) > .4 by alternating cubic; 1-exp(-.001)>.00099
 u=F(76,100)
 assert 1-u+u*u/2-u**3/6>F(2,5)
 v=F(1,1000)
 assert v-v*v/2>F('0.00099')
 low=F('.04')*F('.4')*F('.00099')
 eps=tail/low
 assert eps<F('2e-17')
 print('rejected, absolute, relative, ten-step log odds',nr,float(tail),float(eps),float(10*eps/(1-eps)))
