"""Short-time transfer factors and competing lifts of one hidden momentum."""
from camera import *
from visible import H
from fractions import Fraction as F
def add(i,j):
 return H.get(tuple(np.array(P[i])+P[j]))
def factors(t,m):
 i,j,k,l=t
 z=add(i,j)
 K=[9*sum(x*x for x in P[v]) for v in (z,k,l)]
 n=sum(add(i,v)!=None for v in (k,l))
 rate=[m+x for x in K]
 s=sum(rate)
 norm=50/reduce(lambda a,b:a*b,rate)
 return sorted(x//9 for x in K),K[0]//9,n,norm,np.array([(sum(K)*s-2*sum(a*b for a,b in zip(K,rate)))/s,-s-(n-1)*rate[0],-1])
def exact():
 first=[v[0] for k,v in sorted(possible().items())][:3]
 for m in (1,2,3,4,5,6):
  a,b,c=[factors(t,F(m))[4] for t in first]
  d=sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))
  assert d*(m+30)*(m+36)*(m+42)==216*(m**3+168*m**2+9936*m+171072)
def test():
 exact()
 lifts=[((-1,-2),(1,1),(-1,-1),(1,2)),((-1,-1),(1,0),(-1,-1),(1,2)),((-1,-1),(-1,0),(1,0),(1,1))]
 for word in lifts:
  t=tuple(H[x+(0,)] for x in word)
  s,z,n,norm,a=factors(t,q[61])
  print('triad, merged length, admitted, scaled limit',s,z,n,a,flush=True)
  assert s==[1,2,5]
  probe0=probe([t])
  key,W=next(iter(probe0.items()))
  for h in [.004,.0005]:
   T=[W@calc(key,j,h) for j in (0,1,-1)]
   val=np.r_[T[0],(T[1][0]-T[2][0])/2]/(norm*h*h)
   print('h, scaled, difference',h,val,val-a,flush=True)
   if h==.0005:np.testing.assert_allclose(val,a,rtol=.002,atol=1e-6)
if __name__=='__main__':test()
