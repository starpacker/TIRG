"""Independent interval integration of three ordered OU response rows."""
from itertools import permutations
from functools import lru_cache
from mpmath import iv
from pathlib import Path
import sys
import numpy as np
here8=Path(__file__).resolve().parent
sys.path.insert(0,str(here8.parent/'goal03r7'))
import stencil,inspect
iv.dps=34
R=iv.mpf
unit=10**15
mass=2670105867352688
h=R('.004')
def dot(x,y):return x[0]*y[0]+x[1]*y[1]
def freq(x):return mass+9*dot(x,x)*unit
@lru_cache(None)
def Q(k):return R(k)/unit
@lru_cache(None)
def E(k):return iv.exp(h*Q(k))
@lru_cache(None)
def I(k):return (E(k)-1)/Q(k) if k else h
@lru_cache(None)
def kernels(a,b,c,d,r,i,k,j,l,nested):
 # Exact ordering, with q = (a,b,c,d) in units of 10^-15
 # and frame indices (i,k,j,l) for the two vertex pairs.
 def point(b,i,k):return E(-b*abs(i-k))/Q(b)
 def inner(n):return E(-c*abs(j-n)-d*abs(l-n))/(Q(d)*(Q(c) if nested else 1))
 u=inner(0)/Q(c+d+r)
 A=u*E(-a*i-b*k)/(Q(b)*Q(a+b+c+d))
 C=0
 for n in range(i):
  x=E(-a*(i-n))*point(b,k,n)
  v=a+(b if k>n else -b)
  y=inner(n) if (nested or j>n) else 0
  w=(c if j>n else -c)+(d if l>n else -d)
  assert w+r!=0
  z=y/Q(w+r)
  A+=x*((u-z)*I(v-r)+z*I(v+w))
  if not nested and j<=n:C+=point(d,j,l)*x*E(-r*(n-j))*I(v-r)
  u=(u-z)*E(-r)+z*E(w)
 B=point(b,i,k)*u
 return A,B,C
def moment(p,t):
 gg=gp=gm=0
 for i,k,j,l in permutations(range(4)):
  z=tuple(a+b for a,b in zip(p[i],p[k]))
  if dot(z,z)>9:continue
  x=9*dot(p[k],z);y=-9*dot(p[l],z);r=freq(z)
  idx=(i,k,j,l)
  args=tuple(freq(p[n]) for n in idx)+(r,)+tuple(int(t[n]) for n in idx)
  A,B,C=kernels(*args,False)
  gg+=4*x*y*A/Q(r)
  gp-=2*(y*B+x*C)/Q(r)
  gm-=2*(x+y)*A/Q(r)
  if j<l:
   y=-9*dot(p[j],p[l])
   A,B,_=kernels(*args,True)
   gg+=4*x*y*A
   gp-=2*y*B
   gm-=2*(x+y)*A
 return gg,gp,gm
def audit():
 env=dict(vars(stencil))
 exec(inspect.getsource(stencil.weights).split(' a=np.zeros')[0]+' return out',env)
 exact=env['weights'](0,2,None,'hidden')
 numer=np.zeros(625,dtype=int)
 for key,w in exact.items():
  assert (w*24).denominator==1
  numer[np.ravel_multi_index(key,(5,)*4)]=int(w*24)
 assert max(abs(24*stencil.weights(0,2,None,'hidden')-numer))<1e-12
 rows=[]
 for p in [((-1,-2),(1,0),(-1,0),(1,2)),((-1,-2),(1,1),(-1,0),(1,1)),((-1,-2),(-1,0),(1,0),(1,2))]:
  row=[0,0,0]
  for index in np.flatnonzero(numer):
   v=moment(p,np.unravel_index(index,(5,)*4))
   for n,z in enumerate(v):row[n]+=z*int(numer[index])/(24*R('2.88'))
  print('response',*[str(y) for y in row],flush=True)
  rows.append(row)
 a,b,c=rows
 det=sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))
 print('determinant',det)
 assert R('1.315e-20')<det<R('1.316e-20')
 vals=np.array([[float(x.mid) for x in row] for row in rows])
 np.testing.assert_allclose(vals,np.load(here8/'mix.npz')['T'][:3],atol=1e-15,rtol=0)
if __name__=='__main__':audit()
