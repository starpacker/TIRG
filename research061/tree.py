import numpy as np
from itertools import product,permutations
from scipy.integrate import quad
from functools import lru_cache
from pathlib import Path
ks=np.array([[1,0],[1,2],[-1,-1],[-1,-1]])
q=lambda k:int(1+9*(k@k))
times=[.048,.052,.056,.060,.064]
@lru_cache(None)
def integ(ti,tj,ta,tb,i,j,a,b,p,parallel):
 def outer(u):
  stop=ta if parallel else u
  cuts=sorted({0.,stop,*[v for v in [tb,ta,u] if 0<v<stop]})
  def E(v):return -p*abs(v-u)-b*abs(v-tb)-a*abs(v-ta)
  val=0.
  for x,y in zip(cuts,cuts[1:]):
   z=E(y)-E(x)
   val+=(y-x)*np.exp(E(x))*(np.expm1(z)/z if z else 1.)
  return val*np.exp(-i*(ti-u)-j*abs(tj-u))
 return quad(outer,0,ti,points=sorted({v for v in (tj,ta,tb) if 0<v<ti}),epsabs=1e-16)[0]
def calc(t):
 sums=np.zeros(2)
 for i,j,a,b in permutations(range(4)):
  I,J,A,B=ks[[i,j,a,b]]
  P=I+J
  if q(P)>82:continue
  w=18*(J@P)/q(J)
  S=[t[i],t[j],t[a],t[b],q(I),q(J),q(A),q(B),q(P)]
  sums[0]-=w*9*(A@B)/(q(A)*q(B))*integ(*S,False)
  sums[1]-=w*9*(B@P)/(q(B)*q(P))*integ(*S,True)
 return sums
if __name__=='__main__':
 here=Path(__file__).resolve().parent
 norm=np.exp(2)/2*np.sqrt(460)*19/1.5**7*.0004
 data={}
 for i,j,k in product(range(5),repeat=3):data[i,j,k]=calc([times[r] for r in (i,j,k,k)])
 rows=[]
 for pos,val in data.items():
  rev=data[tuple(4-i for i in pos)]
  rows.append([*pos,*val,*rev,norm*(val-rev).sum()/2])
 p=np.array(rows)
 np.savetxt(here/'all.csv',p,delimiter=',')
 assert abs(p[-1,-1]+7.95301606958979e-9)<1e-18
 print('extremes',p[p[:,-1].argmin()],p[p[:,-1].argmax()])
 print('same frame',p[-1])
 print('largest ratio',abs(p[:,-1]).max()/abs(p[-1,-1]))
