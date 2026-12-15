"""A finite asymmetric process and exact Gaussian counter-order checks."""
import itertools,math
from fractions import Fraction as F
from collections import defaultdict
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
from roc import pilot
def kink(t):
 a=math.exp(-t/2)
 c=t*(1+a)/(1-a)
 return c,1-a*a+t*a*a-c*a*(1-a)
def transfer(t,h,delta):
 c,b=kink(t)
 return c*delta+b*h(t)+quad(lambda s:(1+math.exp(-s)-c*math.exp(-s/2)/2)*h(s),t,70,epsabs=2e-12,limit=500)[0]
def finite():
 # Passive uniform, two-step burn then five frames. The two signs of
 # a circulant drive are interchanged by a spatial reflection.
 for tilt in (0,1,6):
  P=[[F([2,8+tilt,8-tilt][(j-i)%3],18) for j in range(3)] for i in range(3)]
  mu=defaultdict(F)
  for seq in itertools.product(range(3),repeat=7):
   mu[seq[2:]]+=math.prod(P[x][y] for x,y in zip(seq,seq[1:]))/3
  assert sum(mu.values())==1
  assert all(mu[tuple(-j%3 for j in key)]==mu[key[::-1]] for key in mu)
  p=np.array(list(map(float,mu.values())))
  q=np.array([float(mu[key[::-1]]) for key in mu])
  assert np.allclose(p+q,(p+q)[::-1])
  truth=p@np.log(p/q)
  d=1-np.sum(np.sqrt(p*q))
  h=lambda t:np.maximum(0,p-math.exp(t)*q).sum()
  value=transfer(2,h,d)
  assert -1.e-12<=truth<=value+1.e-9
  print('finite drive, truth, upper, sign-mixture KL',tilt,truth,value,0)
def normal():
 for l in (.1,.4,1.):
  v=math.sqrt(2*l)
  def hinge(s):
   t=s/(2*v)
   return ndtr(v-t)-math.exp(s)*ndtr(-v-t)
  for s in [0,1.5,3,5]:
   # Direct evaluation after splitting p and q at a common coordinate threshold
   t=s/(2*v)
   a=math.exp(s/2-l)
   f=ndtr(v-t)-a*ndtr(-t)
   g=a*ndtr(-t)-math.exp(s)*ndtr(-v-t)
   assert abs(f+g-hinge(s))<2e-14
  # p=N(v,1), q=N(-v,1)
  d=1-math.exp(-l)
  upper=transfer(2,hinge,d)
  print('normal l, truth, upper',l,4*l,upper)
  assert upper>=4*l
def numeric():
 # Direct normal calls, independent scalar postprocessing.
 values=pilot()
 for j,d in [(44,.02822),(56,.01328)]:
  s,H=values[j:,0],values[j:,4]
  c,k=kink(s[0])
  b=np.r_[s[1:],161.5]
  charge=H@(b-s+np.exp(-s)-np.exp(-b)+c*(np.exp(-b/2)-np.exp(-s/2)))
  print('floating diagnostic for comparison',c*d+k*H[0]+charge+1e-8)
if __name__=='__main__':
 finite()
 normal()
 numeric()
