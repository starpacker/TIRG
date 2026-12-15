"""Exact postprocessing of the frozen Gaussian enlargement experiment."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial,comb
import hashlib
import numpy as np
base=Path(__file__).resolve().parent
def audit():
 for line in (base/'freeze.sha256').read_text().splitlines():
  h,p=line.split()
  assert hashlib.sha256((base.parent/p).read_bytes()).hexdigest()==h
def exp_pos(x,n=100):
 return sum(x**i/factorial(i) for i in range(n+1))
def phi_up(x):return F('.399')/exp_pos(x*x/2)
def phi_low(x):
 y=x*x/2
 assert y<5
 return F('.3989')/(exp_pos(y)+2*y**101/factorial(101))
def choose(fail):
 # Upper confidence bound by nested lower binomial tails.
 for q0,f in [('2.8','.0025'),('2.6','.0045')]:
  q,f=F(q0),F(f)
  assert f<phi_low(q)*q/(1+q*q)
  # Compare binomial lower tail directly using exact integers.
  n=20000
  if fail>100:continue
  a,b=f.numerator,f.denominator
  total=sum(comb(n,j)*a**j*(b-a)**(n-j) for j in range(fail+1))
  if total*1100 < b**n:return q
 raise ValueError('insufficient center mass')
def conv(x,y):
 z=[F()]*(len(x)+len(y)-1)
 for i,a in enumerate(x):
  for j,b in enumerate(y):z[i+j]+=a*b
 return z
def shift(x,d):
 return [sum(a*comb(i,j)*d**(i-j) for i,a in enumerate(x) if i>=j) for j in range(len(x))]
def integrate(x,d):
 assert min(x)>=0 and x[0]==0
 return phi_up(d)/d*sum(a*factorial(i)/d**i for i,a in enumerate(x))
def terms(q):
 a=F('1.6')
 w=[F(),F('.83'),F('.034')]
 l=[F(),F('.4'),F('.0201')]
 # Coefficientwise upper maximum of yshift(d,limits), and hence of its increments.
 b=[F()]*5
 b[1]=F('.02')*F('2.029')*81+F('.095')*F('47.974')
 for j in range(3):
  b[j]+=w[j]*(F('2.43')+F('5.2')/6)+3*F('1.30')*l[j]
 for j,(c,e) in enumerate(zip(conv(w,w),conv(l,l))):
  b[j]+=c/6+3*e
 b=shift(b,a)
 b[0]=F('9.5')
 y=conv(b,b)
 cost=F('1.6')/F('.96')
 assert y[0]*cost<151
 y[0]=F()
 cy=cost*integrate(y,q+a)
 h=F('.02')*F('2.029')*81
 ch=4*h**3/(27*F(1,120)**2)*integrate([F(),F(),F(),F(1)],q+F('3.2'))
 cp=F('1.125')/(4*135*F('.96')**2)
 rho=(1+1/F('.6'))/(F('.96')*F('.64')**2)
 # (rho*x^2-72)+ / x^3 <= 2 rho^(3/2) / (3 sqrt(3*72)), x=||R||^2.
 cr=F('.00068')
 assert cr**2*27*72>=4*rho**3*F('.000832')**2
 return cp,cr,cy,ch
def kurtosis():
 H=lambda i,j:sum(comb(i,a)*comb(j,a)*comb(2*a,a) for a in range(min(i,j)+1))
 assert sum(H(i,j) for i in range(5) for j in range(5))==1395
 z=[F('6.114'),F('8.27'),F('13.7')]
 for s,c in zip(z,[1395,H(5,5),H(6,6)]):assert s**4>=c
 assert F('.1581')**2<F('.025')
 k=(z[0]+(z[1]*F('.006324')+z[2]*F('.000538'))/F('.1581'))**4
 assert k<1800
 return k
def read():
 y=[];center=[]
 for j in range(32):
  with np.load(base/'raw'/('part%02d.npz'%j)) as d:
   assert d['y'].shape==(10000,3)
   y.append(d['y'])
   if j<2:center.append(d['center'])
 y=np.vstack(y);center=np.vstack(center)
 assert center.shape==(20000,6) and np.isfinite(center).all()
 assert np.isfinite(y).all() and y.min()>=0 and y[:,0].max()<=358
 # Round upper sums to exact dyadics. The guards price is already included.
 def avg(x):
  t=np.ceil(x*2**32)
  assert t.max()*len(t)<2**62
  return F(int(t.astype(np.int64).sum()),len(t)*2**32)
 P=avg(y[:,1])+F('.000001')
 assert P<F('.025') and (1-P/F('.025'))**2>F(14*1800,len(y))
 # -log(1-t) <= t/(1-t). Exact rational comparison using the maximum.
 M=F.from_float(float(y[:,0].max()))
 J=avg(y[:,0])*359/(359-M)+F(7*359,len(y))
 ok=(center[:,:4]<np.array([2.6,.83,.65,.4])-.00001).all(1)&(center[:,4:]>.00001).all(1)
 fail=int((~ok).sum())
 print('guarded p2 average, max J, capped expectation upper, bad centers',float(P),float(M),float(J),fail)
 print('sample means, extrema',y.mean(0),y.min(0),y.max(0))
 print('center minima and maxima',center.min(0),center.max(0))
 return J,choose(fail)
def run():
 audit()
 print('kurtosis ratio',float(kurtosis()))
 for q in [F('2.8'),F('2.6')]:print('p,R,Y,D costs',float(q),list(map(float,terms(q))))
 J,q=read()
 allcost=J+sum(terms(q))
 upper=F('.00165')*(allcost-F('.0224832761477611'))
 print('quantile, supremum upper, T upper, curvature lower',float(q),float(allcost),float(upper),float(-upper*F('5.76')))
 return allcost,upper
if __name__=='__main__':run()
