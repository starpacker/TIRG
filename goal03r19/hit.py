"""Absolute degree bounds on the continuous Duhamel hit cost."""
from fractions import Fraction as F
from mpmath import iv
from itertools import product
R=iv.mpf
iv.dps=40

def pd(m):
 for i in range(3):
  assert m[i][i]>0
  for j in range(i+1,3):
   for k in range(i+1,3):
    m[j][k]-=m[j][i]*m[i][k]/m[i][i]

def shells():
 K={p:9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9}
 k=[9,18,45]
 groups=[[p for p in K if K[p]==s] for s in k]
 tri=[t for t in product(*groups) if all(sum(v)==0 for v in zip(*t))]
 n=[len(g) for g in groups]
 assert n==[6,12,24] and len(tri)==24
 for group,col in zip(groups,zip(*tri)):
  assert all(col.count(i)*len(group)==24 for i in group)
 w=[F(115,1000),F(195,1000),F(920,1000)]
 f=lambda i,j:w[i] if i!=j else F()
 pd([[int(i==j)*n[i]*F('.097')**2-sum(f(l,i)*f(l,j)/n[l] for l in range(3)) for j in range(3)] for i in range(3)])
 pd([[n[i]*F('.056') if i==j else -w[3-i-j]/2 for j in range(3)] for i in range(3)])
 assert sum(x*x/y for x,y in zip(w,n))<F('.202')**2
 for m in [2,6]:assert sum(x*abs(2*t-sum(k)-m) for x,t in zip(w,k))<31
 assert max(abs(2*t-sum(k)) for t in k)==54

def values(hit):
 # Radial upper moments, arbitrary predictable active/passive switching.
 c=R('.16464')
 assert c<1/R(6)-R('.09')**2/4
 def radius(p):
  return iv.sqrt((iv.sqrt(1+4*c*(123+p-2))-1)/(2*c))
 def error(p,d,f):
  return 2*hit**(1-R(d)/p)*f(radius(p))
 a,b,c0=R('.097'),R('.056'),R('.202')
 h=R('.004')
 l=iv.sqrt(123)
 def D0(s):return 31*s**3/(24*iv.sqrt(54))
 def J(s):return 5*s+l*s**3/6+R('1.62')*s**2
 def D1(s):
  return (a+b)*s**2*J(s)+c0*s*(4*h)*(R('1.08')*s+s**2/2)
 def D2(s):
  v=5*s+123*s**3/6+R('1.62')*l*s**2
  g=(5+l*s**2/2+R('3.24')*s)*v
  contact=4*h*(R('1.08')+s)*v
  return h/2*((a+b)*s**2*g+2*c0*s*J(s)**2+c0*s*contact)
 return error(160,3,D0),error(160,5,D1),error(160,7,D2)

def clocks():
 from late import ordinary
 table={
  48:('.1941','.4405','2.448e-11','3.321e-7','2.434e-6'),
  52:('.2130','.4622','4.369e-11','5.821e-7','4.234e-6'),
  56:('.2336','.4842','7.575e-11','9.920e-7','7.167e-6'),
  60:('.2575','.5077','1.280e-10','1.650e-6','1.184e-5'),
  64:('.2885','.5349','2.113e-10','2.681e-6','1.912e-5')}
 rows={}
 for n,t in table.items():
  seq=list(ordinary(n))
  x,u,v,p,_=seq[-1]
  a,b,q,c,d=map(R,t)
  assert x==F('3.008') and u<a and v<b and p<q
  z=values(q)
  assert sum(z[:2])<c and z[2]<d
  rows[n]=z
  if n==60:
   x,u,v,p,_=seq[-2]
   assert x==F('2.56') and u<R('.2539') and v<R('.5059') and p<R('7.770e-10')
   cheap=sum(values(R('7.770e-10'))[:2])
   assert cheap<R('9.465e-6')
 assert cheap+rows[64][2]<R('2.859e-5')
 for n,budget in [(48,'4.567e-6'),(52,'7.750e-6'),(56,'1.283e-5'),(60,'2.077e-5')]:
  both=sum(rows[n][:2])+rows[n+4][2]
  assert both<R(budget)
  print('optimized edge from',n,'upper',budget)

if __name__=='__main__':
 import sys
 shells()
 rows={}
 for n,t,d01,d2,total in [
  (48,'2.503e-14','4.21e-10','3.363e-9','3.784e-9'),
  (52,'5.758e-14','9.44e-10','7.459e-9','8.402e-9'),
  (56,'1.27e-13','2.03e-9','1.590e-8','1.792e-8'),
  (60,'1.28e-10','1.650e-6','1.184e-5','1.349e-5'),
  (64,'2.113e-10','2.681e-6','1.912e-5','2.180e-5')]:
  a=values(R(t))
  rows[n]=a
  assert sum(a[:2])<R(d01) and a[2]<R(d2) and sum(a)<R(total)
  print('hit, D0 D1 D2 total',t,*[float(x.b) for x in a],float(sum(a).b))

 for n,budget in [(48,'7.89e-9'),(52,'1.685e-8'),(56,'1.185e-5'),(60,'2.077e-5')]:
  both=sum(rows[n][:2])+rows[n+4][2]
  assert both<R(budget)
  print('edge from',n,'upper',budget)
 if '--clocks' in sys.argv:
  clocks()
