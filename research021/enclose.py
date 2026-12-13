from pathlib import Path
import numpy as np
import itertools,math
from mpmath import iv
iv.dps=38
def test(i):
 z=np.load(Path(__file__).with_name('case%d.npz'%i))
 w=[iv.exp(iv.mpf(float(x))) for x in z['logits']]
 P=[x/sum(w) for x in w]
 mu=P[0]+P[1]-P[2]-P[3]
 t=[1-mu,1-mu,-1-mu,-1-mu]
 # log probabilities minus weighted log mean
 rows=[]
 for row in z['diff'].T:
  d=[iv.mpf(float(x)) for x in row]
  l=[-iv.log(1+iv.exp(x)) for x in d]
  rows.append([l,[a+b for a,b in zip(l,d)]])
 def dot(a,b):return sum(x*y for x,y in zip(a,b))
 factors=[]
 for row in rows:
  factors.append([(dot(P,L),[v-dot(P,L) for v in L]) for L in row])
 U=[]
 for n in range(2,7):
  total=iv.mpf(0)
  for combo in itertools.combinations_with_replacement(range(4),n):
   c=[combo.count(k) for k in range(4)]
   coeff=(dot(c,t)**2-dot(c,[x*x for x in t]))/(n*(n-1))
   prob=math.factorial(n)*math.prod(P[k]**a/math.factorial(a) for k,a in enumerate(c))
   total+=coeff*prob*math.prod(sum(iv.exp(h+dot(c,L)) for h,L in row) for row in factors)
  U.append(total)
 series=[sum((-1)**j*math.comb(k+1,j+1)*U[j] for j in range(k+1)) for k in range(len(U))]
 lo=max(x.a for x in series[1::2])
 hi=min(x.b for x in series[::2])
 assert 0<lo<=hi and hi-lo<iv.mpf('2e-13')
 print(i,iv.mpf([lo,hi]),hi-lo,flush=True)
for i in range(8):test(i)
