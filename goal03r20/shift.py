"""Passive MH log ratio displacement. Integer Wick contractions, interval totals."""
from itertools import product
from functools import lru_cache
from math import lcm,prod
from mpmath import iv
iv.dps=40
R=iv.mpf
sqrt=iv.sqrt
h=R('.001')
# Use a wider base so no pair sums alias.
P=[10000*a+100*b+c for a,b,c in product(range(-3,4),repeat=3) if a*a+b*b+c*c<=9]
K={10000*a+100*b+c:9*(a*a+b*b+c*c) for a,b,c in product(range(-3,4),repeat=3) if a*a+b*b+c*c<=9}
q={i:K[i]+1 for i in P}
D=lcm(*(K[i]+2 for i in P))*10**6
v={i:D//(K[i]+2) for i in P}
assert len(P)==123
@lru_cache(None)
def coef(t,i):
 a,b={'x':(1000,0),'z':(-q[i],1),'y':(1000-q[i],1)}[t[-1]]
 k=q[i]**(len(t)-1)
 return a*k,b*k
@lru_cache(None)
def cov(t,u,i):
 a,b=coef(t,i)
 c,d=coef(u,i)
 assert v[i]%1000000==0
 return a*c*(v[i]//1000000)+b*d*(D//500)
def total(t,u):return sum(cov(t,u,i) for i in P)
@lru_cache(None)
def pair(t,u):
 out={}
 for i in P:
  for j in P:
   out[i+j]=out.get(i+j,0)+cov(t,t,i)*cov(u,u,j)
 return out
@lru_cache(None)
def cube(t,u,w,k):
 return sum(pair(t,u).get(k-i,0)*cov(w,w,i) for i in P)

class Drive:
 def __init__(self,r):
  self.c={(i,j):(K[i]+K[j]-K[i+j])*q[i+j]**r for i in P for j in P if i+j in K}
  self.m=sum(self.c[i,-i]*v[i] for i in P)
  self.f={k:2*sum(self.c[i,k-i]**2*v[i]*v[k-i] for i in P if k-i in K) for k in P}
 def linear(self,t):
  # first chaos from the mean; contraction leaves X_0 hence vanishes
  a=self.m**2*cov(t,t,0)
  b=sum(self.f[k]*cov(t,t,k) for k in P)
  b+=4*sum(c*self.c[i,-i-j]*v[i]*cov(t,'x',j)*cov(t,'x',-i-j) for (i,j),c in self.c.items())
  return sqrt(R(a)/(10000*D**3)),sqrt(R(b)/(10000*D**3)),R(0)
 def triple(self,T):
  # third order Wick powers for the three ordinary fields
  a=6*self.m**2*cube(*T,0)
  b=60*sum(self.f[k]*cube(*T,k) for k in P)
  one=R(0);three=sqrt(R(a))
  for i in range(3):
   t,u,w=T[i],T[(i+1)%3],T[(i+2)%3]
   # contract u,w internally, times the mean or the second chaos
   d=total(u,w)
   one+=abs(d*self.m)*sqrt(R(cov(t,t,0)))
   three+=abs(d)*sqrt(3*R(sum(self.f[k]*cov(t,t,k) for k in P)))
   # both drive legs paired externally with u,w
   e=2*sum(c*cov(u,'x',k)*cov(w,'x',l) for (k,l),c in self.c.items())
   one+=abs(e)*sqrt(R(cov(t,t,0)))
   # one drive leg paired externally with t
   z={l:2*sum(self.c[k,l]*cov(t,'x',k) for k in P if k+l in K) for l in P}
   three+=sqrt(6*R(sum(z[l]**2*v[l]*pair(u,w)[-l] for l in P)))
  return tuple(u/sqrt(R(10000*D**5)) for u in (one,three,sqrt(R(b))))

def lead():
 f=Drive(0)
 Qf=Drive(1)
 z=[f.linear('qqy'),f.triple(('x','z','z')),f.triple(('z','z','z')),Qf.triple(('y',)*3),f.triple(('y','y','qy'))]
 w=[R(1),1/(2*h),1/(3*h),R(1)/6,R(1)/2]
 b=[sum(d*x[i] for d,x in zip(w,z)) for i in range(3)]
 print('lead by degree 1, 3, 5',*[float(x.b) for x in b])
 return sqrt(sum(x**2 for x in b))

def normal(n):
 return prod(range(n-1,0,-2)) if not n%2 else 0
def root(x,n):return R(x)**(1/R(n))
@lru_cache(None)
def hc(d,n):
 c={1:[0,1],2:[-1,0,1],3:[0,-3,0,1]}[d]
 p=[1]
 for _ in range(n):
  y=[0]*(len(p)+d)
  for i,a in enumerate(p):
   for j,b in enumerate(c):y[i+j]+=a*b
  p=y
 return root(sum(x*normal(i) for i,x in enumerate(p)),n)/sqrt(R(prod(range(1,d+1))))
def correction():
 f=Drive(0)
 m=R(f.m)/(100*D)
 sig2=R(sum(f.f.values()))/(10000*D**2)
 sx=sqrt(R(total('x','x'))/D)
 sy=sqrt(R(total('y','y'))/D)
 sq=sqrt(R(total('qy','qy'))/D)
 t3=sqrt(6*R(sum(cube('x','x','x',k) for k in P))/D**3)
 def ff(p):return m+hc(2,p)*sqrt(sig2)
 def r(p):return h*(ff(p)+(3*sx**3*hc(1,p)+hc(3,p)*t3)/6)
 def nn(a,p):return a*hc(1,p)
 # Fixed-point and vector fourth moments
 fpt=root(m**4+6*m*m*sig2+4*m*sqrt(8*sig2**3)+15*sig2**2,4)
 f0=sqrt(R(f.f[0])/(10000*D**2))
 def full(a):return root(m**4+2*m*m*(a+2*f0**2)+4*m*f0*sqrt(R(15))*a+15*a**2,4)
 # L4 spatial term D for one R times two linear fields
 def cubic(a,b):return r(12)*nn(a,12)*nn(b,12)
 def sqr(a):return r(12)**2*nn(a,12)
 q1=82**2*r(4)
 q2=82*(3*cubic(sy,sy)+3*sqr(sy)+r(12)**3)/6

 sfq=R(sum(q[i]**2*f.f[i] for i in P))/(10000*D**2)
 fq4=full(sfq)

 # fourth moment of unprojected linear-approximation sixth spatial moment
 from math import comb
 v2=R(sum(cov('y','y',i)**2 for i in P))/D**2
 z0=R(0)
 for i in (0,2,4,6):
  z0+=comb(6,i)**2*prod(range(1,i+1))*normal(6-i)**2*sy**12*(v2/sy**4 if i else 1)
 y3=root(z0,4)+3*cubic(sy,sy)+3*sqr(sy)+r(12)**3
 # Translation under the tilt by linear Y
 def tilt(T,u):
  std=sqrt(R(total(T,T))/D)
  A2=4*R(sum(v[i]*sum(f.c[i,j]*cov('x',T,j) for j in P if i+j in K)**2 for i in P))/(10000*D**3)
  B=abs(R(sum(c*cov('x',T,i)*cov('x',T,j) for (i,j),c in f.c.items()))/(100*D**2))
  from math import factorial as fac
  t=R(0)
  for i,j,k in product(range(5),repeat=3):
   if i+j+k!=4 or j%2:continue
   l=2*u-j//2-k
   if l<0:continue
   t+=fac(4*u)*fac(4)*fpt**i*(nn(sqrt(A2),4))**j*B**k*(std**2/2)**l/(fac(i)*fac(j)*fac(k)*fac(l))
  return root(t,4)
 fy2=tilt('y',2)+ff(8)*(2*nn(sy,16)*r(16)+r(16)**2)
 # X z R, with z=-hQX+innovation
 sn=sqrt(R(246)/1000)
 sb=h*sqrt(R(sum(q[i]**2*v[i] for i in P))/D)
 z1=tilt('x',1)*(sqrt(2*h)*r(4)+r(8)*nn(sb,8)+r(8)**2/2)/h
 z2=fpt*(nn(sn,8)**2*r(4)+2*nn(sn,4)*nn(sb,8)*r(8)+nn(sb,12)**2*r(12)
          +nn(sn,4)*r(8)**2+sqr(sb)+r(12)**3/3)/h
 q3=(tilt('y',1)*2*r(8)*nn(sq,8)+tilt('qy',1)*r(8)**2+fy2*82*r(4))/2
 vals=[z1,z2,fq4*q1/82,fq4*q2/82,q3,fy2*y3/12]
 print('params',*[float(x.b) for x in (m,sig2,t3,r(4),r(12),ff(8),fq4)])
 print('correction',*[float(x.b) for x in vals])
 return sum(vals)
if __name__=='__main__':
 value=lead()+correction()
 assert iv.exp(R('1.5'))<R('1.875')**2*R('1.27615')
 assert value*R('1.875')*h**2/2<R('.00182')
 print('RMS shift upper',value*R('1.875')*h**2/2)
