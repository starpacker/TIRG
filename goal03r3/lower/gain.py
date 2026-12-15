"""Static deterministic even-gain budget and frozen auxiliary checks."""
from fractions import Fraction as F
import numpy as np
from pathlib import Path
from mpmath import iv
from math import prod
from itertools import product
from cert import rr,run,positive,scale
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r20'))
import shift as sh
R=iv.mpf
sqrt=iv.sqrt
iv.dps=42
h=R('.001')
w=2*h
zmin=R('1.27615')
zmax=R('1.313')
def even_shift():
 f=sh.Drive(0)
 m=R(f.m)/(100*sh.D)
 sig=sqrt(R(sum(f.f.values()))/(10000*sh.D**2))
 sf=sqrt(R(sum(sh.q[i]**2*f.f[i] for i in sh.P))/(10000*sh.D**2))
 sx=sqrt(R(sh.total('x','x'))/sh.D)
 sy=sqrt(R(sh.total('y','y'))/sh.D)
 sq=sqrt(R(sh.total('qy','qy'))/sh.D)
 sb=sqrt(R(sum(sh.q[i]**2*sh.v[i] for i in sh.P))/sh.D)*h
 t3=sqrt(6*R(sum(sh.cube('x','x','x',k) for k in sh.P))/sh.D**3)
 N=lambda p:sh.hc(1,p)
 Fp=lambda p:m+sh.hc(2,p)*sig
 Qp=lambda p:m+sh.hc(2,p)*sf
 r=h*(Fp(8)+(3*sx**3*N(8)+sh.hc(3,8)*t3)/6)
 sig2=sig**2
 fpt=sh.root(m**4+6*m*m*sig2+4*m*sqrt(8*sig2**3)+15*sig2**2,4)
 f0=sqrt(R(f.f[0])/(10000*sh.D**2))
 def full(a):return sh.root(m**4+2*m*m*(a+2*f0**2)+4*m*f0*sqrt(R(15))*a+15*a**2,4)
 def nn(a,p):return a*N(p)
 def tilt(T,u):
  std=sqrt(R(sh.total(T,T))/sh.D)
  A2=4*R(sum(sh.v[i]*sum(f.c[i,j]*sh.cov('x',T,j) for j in sh.P if i+j in sh.K)**2 for i in sh.P))/(10000*sh.D**3)
  B=abs(R(sum(c*sh.cov('x',T,i)*sh.cov('x',T,j) for (i,j),c in f.c.items()))/(100*sh.D**2))
  from math import factorial as fac
  t=R(0)
  for i,j,k in product(range(5),repeat=3):
   if i+j+k!=4 or j%2:continue
   l=2*u-j//2-k
   if l<0:continue
   t+=fac(4*u)*fac(4)*fpt**i*(nn(sqrt(A2),4))**j*B**k*(std**2/2)**l/(fac(i)*fac(j)*fac(k)*fac(l))
  return sh.root(t,4)
 FY=tilt('y',1)+Fp(8)*r
 FQY=tilt('qy',1)+Fp(8)*82*r
 QFY=Qp(8)*(N(8)*sy+r)
 b=sb*N(8)+r
 xz=tilt('x',1)*(sqrt(w)*fpt+Fp(8)*b)
 zz=Fp(8)**2*b**2+2*sqrt(w)*Fp(8)**2*b+sqrt(3)*123*w*full(sig2)**2
 val=R('1.875')*h*h/4*(xz+zz+h*(full(sf**2)**2+FY*(FQY+QFY)))
 print('even log shift',val)
 return val
def exact_xf(i):
 f=sh.Drive(0)
 v=sh.v;K=sh.K
 a=sum((c*(K[j+k]==i)+f.c[j,-j-k]*(K[k]==i)+f.c[k,-j-k]*(K[j]==i))**2*v[j]*v[k]*v[j+k] for (j,k),c in f.c.items())
 return R('1.875')*sqrt(6*R(a)/(90000*sh.D**3))
def base(i,d,p=4):
 g=R(i+1)
 p0=R('4.168')
 f=sh.Drive(0)
 F2=R(next(f.f[t] for t in sh.P if sh.K[t]==i))/(10000*sh.D**2)
 norm=lambda j:sh.hc(1,j)
 Cx=lambda j:sqrt(R(d)/g)*norm(j)
 Cs=lambda j:sqrt(p0)*norm(j)
 # Bare Gaussian radial moment recurrence, divided by no normalization.
 mu=[R(1)]
 from math import factorial
 for j in range(1,p+1):
  mu.append(sum(2**(l-1)*factorial(j-1)/R(factorial(j-l))*mu[j-l]*sum(R(1)/s**l for s in sh.q.values()) for l in range(1,j+1)))
 Sp=mu[-1]**(1/R(p))
 G8=sqrt((1+R(2*p-2)/d)*g+(2*p-1)*Sp/2)
 t0=next(t for t in sh.P if sh.K[t]==i)
 Fbare=sqrt(2*sum(R(c)**2/(sh.q[j]*sh.q[k]) for (j,k),c in f.c.items() if j+k==t0)/10000)
 drive=lambda j:R('1.875')**(R(2)/j)*sqrt(F2)*sh.hc(2,j)
 # shell norm and linear score residual

 X4=R(prod(d+2*a for a in range(p//2)))**(1/R(p))/sqrt(g)
 Hess=g*X4**2+Cs(2*p)**2*Cx(2*p)**2/2
 t=(p-1+sqrt(R((p-1)**2)+4*(p-1)*(d+Hess)))/2
 R4=w*t/d+h*h*(G8**2+drive(2*p)**2)
 power=R4**2+4*w*((1-h*g)*X4+h*Cs(3*p)**3/6)**2/(d*d)+2*w*w/d
 P4=sqrt(power)
 noise=2*h*sqrt(w/d)*Fbare
 A2=sqrt((2*h*(exact_xf(i)/d+h*G8*drive(4)))**2+noise**2)
 fixed=h*h*Fbare**2
 return P4,A2,fixed
def audit():
 shift=even_shift()
 z=np.load(Path(__file__).with_name("static.npz"))["base"]
 assert z.shape==(24576,3,8)
 single,lo,dg,edges=run(z)
 assert lo>=F(".2547")
 costs=[]
 for i,d,s,e,l in [(9,6,54,'.002','1.2'),(18,12,27,'.004','.65'),(45,24,7,'.008','.30')]:
  P4,A2,fixed=base(i,d)
  det=shift*P4+R('.00182')*A2+fixed
  b=R('.00104')
  for j in [3]:
   cp=base(i,d,2*j+2)[0]
   val=b**(2-2/R(j))*cp**(2+2/R(j))/((j+1)*R(l))**(2/R(j))*(R(j)/(j+1))**2
   mgf=(R(e)/2*R('4.49')*zmax*val*10**12+R(11)/24576/R(e))/zmin
  data=z[:,len(costs),:]
  y=data[:,0]*data[:,2]
  assert y.min()>=0 and y.max()<1.e4
  upper=R(sum(map(int,np.ceil(y*2**26))))/2**26/len(y)+R("1e-5")
  bound=upper/zmin+det*10**6+mgf+R(l)*b*b*10**6
  print(i,'C4,C8,A2,fixed,det,Young,MGF,data,total (last six in micro)',*[float(t.b) for t in (P4,cp,A2,fixed*10**6,det*10**6,R(l)*b*b*10**6,mgf,upper/zmin,bound)])
  cost=F(int(float(bound.b)*10000)+1,10000)
  assert bound<rr(cost)
  costs.append(cost/s)
 print("single ratios",*[float((rr(c)/sqrt(rr(m))).b) for c,m in zip(costs,single)])
 def test(b):
  for v in product((-1,1),repeat=3):
   x,y,z=[s*c/b for s,c in zip(v,costs)]
   diag=[v-a*a for v,a in zip(dg,(x,y,z))]
   for a,c,d in product(*edges):
    if not positive(diag,(a-x*y,c-x*z,d-y*z),F(0)):return False
  return True
 a,hi=0,6000
 assert test(F(hi,10000))
 while hi-a>1:
  m=(a+hi)//2
  if test(F(m,10000)):hi=m
  else:a=m
 print("all ratios below",hi/10000)
 assert hi<=4420
if __name__=='__main__':audit()
