"""Observable sign and reversal projection, Lipschitz bounds and checks."""
import math,itertools
import numpy as np
from fractions import Fraction as Q
from mpmath import iv
iv.dps=44
R=iv.mpf
cap=161.5
def clip(p,q):
 # perspectives extended even to signed approximate densities
 m=(p+q)/2;d=abs((p-q)/2)
 if m>0 and d<=m/2:
  v=d*math.log((m+d)/(m-d))
  return v,v
 a=.5*math.log(3)
 return max(0,m*a+(math.log(3)+4/3)*(d-m/2)),max(0,m*a+324*(d-m/2))
def tailprice():
 assert .5*math.log(3)+324*.499>cap
 # two sources: L1 norm <=delta per normalized direction + true tail
 for delta in (Q(28,10**19),Q(39,10**19)):
  print('transfer lower/upper',float(4*delta),float(486*delta+Q(19,10**18)))
# finite state, passive start, noncommuting matrices: two hidden rings, parity swap by i -> i+3
def finite():
 # alternate sign carrier independent of position: around two triangles
 def alt(g):
  A=np.full((6,6),Q(0))
  for i in range(6):
   z=1-2*(i//3)
   A[i,i]=Q(1,2)
   for k in (-1,1):
    A[i,(i+k)%3+3*(i//3)]=Q(1,5)+z*g*(1+(i%3==0))*k
   A[i,(i+3)%6]=Q(1,10)
  return A
 def full(g,channel,method):
  K=alt(g)
  assert all(x==1 for x in K.sum(axis=1))
  E=np.array([[Q(1,20)+Q(17,20)*int((i%3 if channel=='A' else (i%3 if i<3 else (-i)%3))==j) for j in range(3)] for i in range(6)],object)
  init=np.full(6,Q(1,6))@K@K
  if method==0:
   def branch(v,k):
    if k==1:return list(v@E)
    return sum([branch((v*e)@K,k-1) for e in E.T],[])
   return np.array(branch(init,5),object)
  # Independent sum via tensor transfer from last factor; no outer simulations.
  b=E
  for _ in range(4):b=(E[:,:,None]*(K@b)[:,None,:]).reshape(6,-1)
  return init@b
 def coefficients(channel):
  # Extract all Taylor slices by finite transfer convolution, no differencing of p.
  K=alt(Q(0));D=alt(Q(1,14))-K
  state=np.zeros((8,1,6),object);state[0]=Q(1,6)
  E=np.array([[Q(1,20)+Q(17,20)*int((i%3 if channel=='A' else (i%3 if i<3 else (-i)%3))==j) for j in range(3)] for i in range(6)],object)
  for j in range(6):
   new=state@K
   new[1:]+=state[:-1]@D
   if j>=1:new=(new[:,:,None,:]*E.T).reshape(8,-1,6)
   state=new
  return state.sum(2)
 for channel in ('A','B'):
  g=Q(1,14)
  pp=full(g,channel,0);pm=full(-g,channel,1)
  assert np.array_equal(pp,full(g,channel,1))
  assert np.array_equal(pp,pm)==(channel=='A')
  def rev(p):return p.reshape((3,)*5).T.ravel()
  co=coefficients(channel)
  assert (co.sum(0)==pp).all()
  assert ((co[::2].sum(0)-co[1::2].sum(0))==pm).all()
  odd=np.array([c-rev(c) for c in co])
  assert np.all(odd[0]==0) and all(sum(t)==0 for t in co[1:])
  assert (np.all(odd[1::2]==0))==(channel=='A')
  print('finite transfer nonzero reversal orders',channel,[i for i,c in enumerate(odd) if any(c)])
  p0=full(Q(0),channel,1)
  assert np.array_equal(rev(p0),p0)
  q=rev(pp)
  assert sum(pp)==sum(q)==1
  def fl(p):return R(p.numerator)/p.denominator
  true=sum(fl(x)*iv.log(fl(x)/fl(y)) for x,y in zip(pp,q))
  # perturbed SIGNED trial incl. lost mass, exact L1 charges
  bad=pp.copy();bad[0]-=Q(1,300)
  delta=float(sum(abs(b-a) for a,b in zip(pp,bad)))
  for trial,err in [(pp,0.),(bad,delta)]:
   l,u=np.sum([clip(float(x),float(y)) for x,y in zip(trial,rev(trial))],axis=0)
   l-=4*err;u+=486*err
   assert l-1.e-12<=float(true.a)<=float(true.b)<=u+1.e-12
   # Rational input, interval arithmetic extension of the two supporting envelopes
   L=R(0);U=R(0)
   for i,j in zip(trial,rev(trial)):
    a=(i+j)/2;b=abs(i-j)/2
    if a>0 and b<=a/2:
     cost=fl(b)*iv.log(fl((a+b)/(a-b)))
     L+=cost;U+=cost
    elif a!=0 or b!=0:
     val=fl(a)*iv.log(3)/2+(iv.log(3)+R(4)/3)*fl(b-a/2)
     L+=max(R(0),val)
     U+=max(R(0),fl(a)*iv.log(3)/2+324*fl(b-a/2))
   if not err and (abs(pp-q)*2<=pp+q).all():
    assert L.a<=true.b and L.b>=true.a
   else:
    assert L-4*fl((Q(1,300) if err else Q(0)))<true<U+486*fl(Q(1,300) if err else Q(0))
   print('finite',channel,'true',true,'bracket float',l,u)
  assert true>0
def gaussian():
 # bivariate OU observed at 5 times, covariance of complex plane increments
 J=np.array([[0.,-1.],[1.,0.]])
 for angle in (0,.14):
  T=np.exp(-.2)*(np.cos(angle)*np.eye(2)+np.sin(angle)*J)
  F=np.block([[np.linalg.matrix_power(T,i-j) if i>=j else np.linalg.matrix_power(T.T,j-i) for j in range(5)] for i in range(5)])
  for v in (0,.04):
   P=F+v*np.eye(10)
   rev=np.arange(10).reshape(5,2)[::-1].ravel()
   B=P[rev][:,rev]
   I=(np.trace(np.linalg.solve(B,P))-10)/2
   # independent causal conditional Gaussian KL, check full quadratic formula
   total=0.
   for i in range(2,10,2):
    def cond(A):
     C=A[i:i+2,:i]@np.linalg.inv(A[:i,:i])
     return C,A[i:i+2,i:i+2]-C@A[:i,i:i+2]
    M,S=cond(P);N,D=cond(B)
    total+=(np.trace(np.linalg.solve(D,S+(M-N)@P[:i,:i]@(M-N).T))-2+np.linalg.slogdet(D)[1]-np.linalg.slogdet(S)[1])/2
   # x=tanh(z/2); z=log(p/q), paired integral exactly I by symmetry
   assert abs(total-I)<1e-12 and (abs(I)<1e-12)==(angle==0)
   if v==0:assert abs(I-16*math.sin(angle)**2/math.expm1(.4))<1e-12
   print('Gaussian',angle,v,I,total)
def invisible(h,power,threshold):
 # A normalized phase harmonic in the kernel of all degree <6h moments
 k=(h,h,h,-3*h//2,-3*h//2)
 assert sum(k)==0 and k[::-1]!=k and k[::-1]!=tuple(-x for x in k)
 # complex circle radius sqrt(power), noise variance .000748
 t=R(power)/R(".000748")
 def angular(n):
  return iv.exp(-t)*sum(t**(j+R(n)/2)*iv.gamma(1+j+R(n)/2)/(math.factorial(j)*math.factorial(j+n)) for j in range(600))
 a=angular(h)**3*angular(3*h//2)**2
 # density 1+eta W with W=(cos k - cos reverse)/2. E W^2 under baseline=1/4
 eta=R('.05')
 low=(eta*a)**2/2
 print('phase attenuation lower',a,'KL lower',low)
 assert low>R(threshold)
 d=3*h-1
 nodes=math.comb(d+30,30)//((4*d+1)*(4*d+1)*4)
 print('rank lower bound for degree',2*d,'both cameras, nodes',nodes,'nodes per second over 8h',nodes//28800)
if __name__=='__main__':
 tailprice();finite();gaussian();invisible(10,'.1','1e-5');invisible(30,'.2','1e-9')
