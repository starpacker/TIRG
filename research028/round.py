from pathlib import Path
import numpy as np
from fractions import Fraction as Q
from math import comb,factorial
from screen import basis,movie
from audit import nodes
def validate():
 nodes(26)
 B=basis(.05)
 worst=0
 for cell in range(120):
  t=Q(cell,20)-3
  for i,k in np.ndindex(7,7):
   true=sum(comb(k,j)*t**(k-j)*Q(comb(i,j),20**j*comb(6,j)) for j in range(min(i,k)+1))
   err=abs(Q(B[cell,i,k])-true)/3**k
   worst=max(worst,err)
 assert worst<Q('1e-13')
 print('basis relative to 3^k',float(worst))
 for i in range(8):
  z=movie(i)
  assert np.all((z['V']>=0)&(z['V']<1))
  for name,limit in zip('ALSTH',[24,9200,11,11,110]):
   for c in z[name]:
    assert sum(abs(Q(x))*Q('3.01')**sum(idx) for idx,x in np.ndenumerate(c))<limit
 u=Q(1,2**53)
 def gamma(n):return n*u/(1-n*u)
 assert 24*((1+worst)**2*(1+gamma(20))-1)<Q('1e-10')
 # polynomial evaluation, coordinate error, add mixed terms
 assert (1+Q('4e-15')/3)**6*(1+gamma(50))-1<Q('5e-14')
 assert 9300*Q('5e-14')<Q('5e-10')
 # Taylor + ten exact-range squarings
 for b,cap in [(Q(80),Q('6e-11')),(Q(1),Q('4e-12'))]:
  z=b/1024
  rel=Q('1.2')*(z**8/factorial(8)+gamma(18))
  tot=(1+rel)**1024*(1+u)**1023-1
  print('relative exp',float(tot))
  assert tot<cap
 assert 24*Q('5e-14')+Q('4e-12')<Q('.00099')*Q('8e-9')
 assert gamma(10000)<Q('2e-12')
 # log error budgets: node weights, edge+initial, rejection correction,
 # summations, quadrature. Leave slack in final rational inflation.
 bound=113*(Q('1.1e-9')+Q('1e-9')+Q('1e-11'))+10*Q('9e-9')+Q('4e-8')
 print('log error budget',float(bound))
 assert bound<Q('5e-7')
if __name__=='__main__':validate()
