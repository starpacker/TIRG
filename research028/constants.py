from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research027'))
from bernstein import F,shift,movie
from itertools import groupby
import numpy as np
def norm(t,x,v,r):
 return sum(abs(b)*x**i*v**j*(i/x+j/v)**r for (i,j),b in np.ndenumerate(t) if b)
def verify(k):
 z=movie(k)
 runs=[len(list(g)) for a,g in groupby(z['take']) if not a]
 assert max(runs)<=2 and runs.count(2)<=2 and sum(runs)<=10
 # Complex analytic box for a single free coordinate
 x=F('3.1');v=F('.55')
 h=z['H'][0]
 for r in [1,2]:
  assert sum(abs(F(b))*x**i*(i/x)**r for i,b in enumerate(h))<(17 if r==1 else 15)
 for l,s,t,a,V in zip(z['L'],z['S'],z['T'],z['A'],z['V']):
  assert min(V)>=0
  q=shift(l);q[0,0]=0;q[0,2]+=250
  g=abs(q)+np.maximum(abs(shift(s)),abs(shift(t)))
  assert sum(b*3**i for (i,j),b in np.ndenumerate(g) if j==0)<2
  assert sum(b*3**i*6**(j-1) for (i,j),b in np.ndenumerate(g) if j)>0
  assert sum(b*3**i*6**(j-1) for (i,j),b in np.ndenumerate(g) if j)<10
  a=abs(shift(a))
  assert norm(a,x,v,0)<F('.7')
  assert norm(a+g,x,v,1)<14
  assert norm(a+g,x,v,2)<35
 print('verified coefficient bounds',k,flush=True)
def error(r,n):
 # r is number of incident rejection edges, count at most two other edges
 D=(2+r)*255+17
 H=(2+r)*535+15
 C=D*F('.028125')+H*F('.046875')**2/2
 assert C<[17,24,32][r]
 return F(16,3)*F('2.72')**[17,24,32][r]*(1+D*F('.05'))*(4/F('.00099'))**r/4**(2*n)
if __name__=='__main__':
 for k in range(8):verify(k)
 for n in [8,24,26,28]:
  e=[error(r,n) for r in range(3)]
  agg=113*e[0]+20*e[1]+2*e[2]
  print(n,list(map(float,e)),float(agg))
  if n==26:assert agg<F('6e-8')

