"""Independent strict ball certificate for W_l^2 |quintic B3|^2 Mehler majorant.
Source Gaussian + independent proposal1 integrated exactly. Both Pi contractions
relaxed; 13^3 spatial average via translation and signed-permutation symmetry.
No physical acquisition; only linear Gaussian reference, not actual drift.
"""
from pathlib import Path
import sys, math, json,itertools
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import factorial
import numpy as np
from mpmath import iv
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from mh_weak_B_gate_harmonic_guard import exact_build
from mh_weak_B_gate_harmonic_wick import matchings
from mh_augmented_direction_covariance import W,K,Q
iv.dps=45
N=len(K); assert N==123;h=F(1,1000);s=[1/(F(int(k))+F(18,10))for k in K];d=[1-h*int(q) for q in Q];v=2*h*N
vref=sum(di*di*si+2*h for di,si in zip(d,s));delta=v-vref
# Ball arithmetic using complex binary64. Conservative l1 modulus bound,
# outward inflation >> IEEE error for every operation, no BLAS accumulation.
EPS=1e-13
TINY=1e-290 # absolute loss allowance covering any subnormal intermediates
class Ball:
 def __init__(self,m,r=0):
  self.m=np.asarray(m,dtype=np.complex128);self.r=np.asarray(r,dtype=np.float64)
  assert np.all(np.isfinite(self.m))and np.all(np.isfinite(self.r))and np.all(self.r>=0)
 @staticmethod
 def rational(q):
  q=F(q);z=float(q);err=abs(F.from_float(z)-q)
  return Ball(z, np.nextafter(float(err),np.inf) if err else 0)
 def mag(self):return (np.abs(self.m.real)+np.abs(self.m.imag))*(1+EPS)
 def __add__(a,b):
  if not isinstance(b,Ball):b=Ball.rational(b)
  m=a.m+b.m; r=(a.r+b.r+EPS*(a.mag()+b.mag()))*(1+EPS)+TINY
  return Ball(m,r)
 __radd__=__add__
 def __neg__(a):return Ball(-a.m,a.r)
 def __sub__(a,b):return a+-b
 def __mul__(a,b):
  if not isinstance(b,Ball):b=Ball.rational(b)
  x=a.mag();y=b.mag();m=a.m*b.m
  r=(x*b.r+y*a.r+a.r*b.r+EPS*x*y)*(1+EPS)+TINY
  return Ball(m,r)
 __rmul__=__mul__
 def upper(a):return np.nextafter(a.m.real+a.r,np.inf)
 def lower(a):return np.nextafter(a.m.real-a.r,-np.inf)
# signed permutations of spatial difference; orbit reps (0<=i<=j<=k<=6)
lags=list(itertools.combinations_with_replacement(range(7),3));mult=[]
for p in lags:
 T={tuple((a*b)%13 for a,b in zip(q,e))for q in set(itertools.permutations(p))for e in itertools.product((-1,1),repeat=3)};mult.append(len(T))
assert sum(mult)==13**3
def phase(j):
 theta=2*iv.pi*j/13
 a=iv.cos(theta);b=iv.sin(theta)
 def box(t):
  lo=math.nextafter(float(t.a),-math.inf);hi=math.nextafter(float(t.b),math.inf);z=(lo+hi)/2;err=math.nextafter(max(z-lo,hi-z),math.inf);return z,err
 x,rx=box(a);y,ry=box(b);return x+1j*y,math.nextafter(rx+ry,math.inf)
phas=[phase(j)for j in range(13)]
def ph(v0):
 j=[sum(int(x)*int(y)for x,y in zip(v0,l))%13 for l in lags]
 return Ball([phas[k][0]for k in j],[phas[k][1]for k in j])
PH=[ph(k)for k in W]
# exact Gaussian covariance derivative matrices C0,C1,C2. F=z^T B z.
keys={tuple(k)for k in W}
BN=[[(-9*int(a@b)if tuple(a+b)in keys else 0)for b in W]for a in W]
B=[[F(a,50)for a in q]for q in BN]
C0=[[s[i] if j==N-1-i else F(0)for j in range(N)]for i in range(N)]
C1=[[2*s[i]*s[j]*B[i][j]for j in range(N)]for i in range(N)]
# C2=4 S B S B S, exploiting inversion invariance.
C2=[[4*s[i]*s[j]*sum((F(BN[N-1-i][k]*BN[k][j],2500)*s[k]for k in range(N) if BN[N-1-i][k] and BN[k][j]),F(0))for j in range(N)]for i in range(N)]
Cs=[C0,C1,C2]
assert all(C[i][j]==C[j][i]for C in Cs for i in range(N)for j in range(N))
print('covariance exact',flush=True)
W0,_=exact_build();W2=defaultdict(F)
# Verify the complete signed-permutation orbit and translation invariance
# on the exact coefficients, rather than assume symmetry of the witness.
index={tuple(k):i for i,k in enumerate(W)}
for t in W0:assert all(sum(int(W[i%N,j])for i in t)==0 for j in range(3))
for p in itertools.permutations(range(3)):
 for sg in itertools.product((-1,1),repeat=3):
  mp=[index[tuple(int(k[j])*sign for j,sign in zip(p,sg))]for k in W]
  assert all(W0[tuple(sorted(i//N*N+mp[i%N]for i in t))]==a for t,a in W0.items())
  assert all(BN[mp[i]][mp[j]]==BN[i][j]for i in range(N)for j in range(N))

# Normal-order W², integrate independent proposal1 and keep source-only terms.
for t,a in W0.items():
 for u,b in W0.items():
  z=t+u
  for p,k in matchings(tuple(range(6))):
   if any(z[i]//N!=z[j]//N or z[i]%N+z[j]%N!=N-1 for i,j in p):continue
   q=tuple(sorted(z[i]for i in k))
   if any(i>=N for i in q):continue
   c=a*b
   for i,j in p:c*=s[z[i]] if z[i]<N else 2*h
   W2[q]+=c
W2={t:a for t,a in W2.items()if a}
# Orthogonal norm of W (all triads no opposite pair) independently recovers constant.
direct=F(0)
for t,c in W0.items():
 assert not any(i//N==j//N and i%N+j%N==N-1 for i,j in itertools.combinations(t,2))
 norm=F(1)
 for i in t:norm*=s[i] if i<N else 2*h
 for k in Counter(t).values():norm*=factorial(k)
 direct+=c*c*norm
 assert W2[()]>=0
assert direct==W2[()]
print('W2 wick',Counter(map(len,W2)),flush=True)
# Source Wick expectation after tilt: every pair uses ΔC=Cλ-C0,
# whose first nonzero order is λ. Only up to two such pairs can contribute.
P=[W2,defaultdict(F),defaultdict(F)]
for t,a in W2.items():
 for p,k in matchings(tuple(range(len(t)))):
  if not p or len(p)>2:continue
  q=tuple(t[i]for i in k)
  if len(p)==1:
   i,j=p[0];P[1][q]+=a*C1[t[i]][t[j]];P[2][q]+=a*C2[t[i]][t[j]]
  else:
   (i,j),(l,m)=p;P[2][q]+=a*C1[t[i]][t[j]]*C1[t[l]][t[m]]
P=[{t:a for t,a in p.items()if a}for p in P]
print('contracted', [len(p)for p in P],flush=True)
def dotphase(vals):
 z=Ball(0)
 for j,a in enumerate(vals):
  if a:z=z+PH[j]*Ball.rational(a)
 return z
# Linear mean under tilted gaussian: m_i=(Cλ l)_i, l_j=d_j(t+phase_j u).
MV={}
for i in sorted(set(k for p in P for t in p for k in t)):
 q={}
 for k,C in enumerate(Cs):
  a=[C[i][j]*d[j]for j in range(N)]
  q[k,1,0]=Ball.rational(sum(a));q[k,0,1]=dotphase(a)
 MV[i]=q
# polynomial keys (λ order,t degree,u degree), truncate unnecessary terms
def add(D,k,v):D[k]=D.get(k,Ball(0))+v
def mul(A,B):
 D={}
 for (i,a,b),v in A.items():
  for (j,c,d),u in B.items():
   if i+j<=2 and a+c<=4 and b+d<=6:add(D,(i+j,a+c,b+d),v*u)
 return D
QQ={}
for k,p in enumerate(P):
 for t,a in p.items():
  q={(k,0,0):Ball.rational(a)}
  for i in t:q=mul(q,MV[i])
  for z,u in q.items():add(QQ,z,u)
print('Q poly',len(QQ),flush=True)
# Tilt MGF normalizing determinant expansion and l^T Cλ l/2 expansion.
F0=sum(B[i][N-1-i]*s[i]for i in range(N))
tr2=sum((B[N-1-i][j]*B[N-1-j][i]*s[i]*s[j]for i in range(N)for j in range(N)),F(0))
def quad(C,k):
 a=[sum((C[i][j]*d[i]*d[j]for i in range(N)),F(0))for j in range(N)]
 # second point phases multiply; sum coefficients by summed frequency mod 13
 co=defaultdict(F)
 for i in range(N):
  for j in range(N):
   if C[i][j]:co[tuple((W[i]+W[j])%13)]+=C[i][j]*d[i]*d[j]/2
 qq=Ball(0)
 for p,z in co.items():
  if z:qq=qq+ph(p)*Ball.rational(z)
 return {(k,2,0):Ball.rational(sum(a)/2),(k,1,1):dotphase(a),(k,0,2):qq}
g1=quad(C1,1);g2=quad(C2,2);g1[1,0,0]=Ball.rational(F0)
Z={(0,0,0):Ball(1)}
for q,u in g1.items():add(Z,q,u)
# exp of F0 λ+ tr((SB)^2)λ² + (1/2) l^T (λC1+λ²C2) l
for q,u in g2.items():add(Z,q,u)
add(Z,(2,0,0),Ball.rational(tr2))
for q,u in mul(g1,g1).items():add(Z,q,u*F(1,2))
AZ=mul(QQ,Z)
# base Gaussian M moments at two points via Isserlis recurrence.
sigma=sum(di*di*si for di,si in zip(d,s));cross=dotphase([di*di*si for di,si in zip(d,s)])
GG={(0,0):Ball(1)}
for k in range(1,11):
 for a in range(max(0,k-6),min(k,4)+1):
  b=k-a
  if a:
   z=Ball(0)
   if a>=2:z=z+GG[a-2,b]*((a-1)*sigma)
   if b:z=z+GG[a-1,b-1]*cross*b
  else:z=GG[0,b-2]*((b-1)*sigma)if b>=2 else Ball(0)
  GG[a,b]=z
# The two scalar polynomials are the conditional Mehler squares with Pi relaxed.
AA={4:F(1),2:14*v,0:19*v*v}
BB={6:F(1),4:6*delta+27*v,2:9*delta*delta+54*v*delta+162*v*v,0:27*v*delta*delta+162*v**3}
ans=Ball(0); base={}
for a in (0,2,4):
 for b in (0,2,4,6):
  va=AA[a];vb=BB[b]
  q=Ball(0)
  for (k,i,j),z in AZ.items():
   if k!=2 or i>a or j>b:continue
   q=q+z*GG[a-i,b-j]*(F(factorial(a),factorial(a-i))*F(factorial(b),factorial(b-j))*2)
  ans=ans+q*(va*vb)
  totalq=Ball(0)
  for jj,nn in enumerate(mult):totalq=totalq+Ball(np.broadcast_to(q.m,(len(mult),))[jj],np.broadcast_to(q.r,(len(mult),))[jj])*F(nn,13**3)
  base[f'{a},{b}']=[float(totalq.lower()),float(totalq.upper())]
# Independent exact rational check at zero spatial lag (all phases=1).
# Here t,u collapse to a single scalar. Use exact truncated λ-polynomial
# coefficients and univariate Gaussian moments, no Ball or complex arithmetic.
def fmul(A,B):
 D=defaultdict(F)
 for (k,i),v in A.items():
  for (l,j),u in B.items():
   if k+l<=2 and i+j<=10:D[k+l,i+j]+=v*u
 return dict(D)
FM={}
for i in MV:FM[i]={(k,1):sum((Cs[k][i][j]*d[j]for j in range(N)),F(0))for k in range(3)}
FQ=defaultdict(F)
for k,p in enumerate(P):
 for t,a in p.items():
  q={(k,0):a}
  for i in t:q=fmul(q,FM[i])
  for z,u in q.items():FQ[z]+=u
u1=sum((C1[i][j]*d[i]*d[j]/2 for i in range(N)for j in range(N)),F(0))
u2=sum((C2[i][j]*d[i]*d[j]/2 for i in range(N)for j in range(N)),F(0))
N1={(1,0):F0,(1,2):u1}; NZ={(0,0):F(1),**N1,(2,0):tr2,(2,2):u2}
for k,a in fmul(N1,N1).items():NZ[k]=NZ.get(k,F(0))+a/2
FZ=fmul(FQ,NZ)
def gmoment(j):
 if j%2:return F(0)
 return F(factorial(j),2**(j//2)*factorial(j//2))*sigma**(j//2)
fa=defaultdict(F)
for a,x in AA.items():
 for b,y in BB.items():fa[a+b]+=x*y
exact=F(0)
for j,c in fa.items():
 for (k,i),z in FZ.items():
  if k==2 and i<=j:exact+=c*z*2*F(factorial(j),factorial(j-i))*gmoment(j-i)
assert F.from_float(float(ans.lower()[0]))<=exact<=F.from_float(float(ans.upper()[0]))
assert all(np.abs(ans.m.imag)<=ans.r)
# average exact multiplicity; normalize (h/24)^2. Sum explicitly, no BLAS.
total=Ball(0)
for j,n in enumerate(mult):total=total+Ball(ans.m[j],ans.r[j])*F(n,13**3)*(h/24)**2
assert abs(total.m.imag)<=total.r
up=float(total.upper());lo=float(total.lower())
assert lo>0
L=math.nextafter(float(iv.sqrt(iv.mpf(up)).b),math.inf)
result=dict(scope='strict linear Gaussian reference W_l² Mehler B3 upper with both projections dropped; no actual shift',
    variance_interval=[lo,up],L2_upper=L,mid=float(total.m.real),ball_radius=float(total.r),
    lags=len(lags),spatial_points=sum(mult),W2_terms=len(W2),tilt_terms=[len(p)for p in P],Fmean=float(F0),
    phase='mpmath interval 45 decimal digits with outward binary64 endpoint conversion',
    ball_guard=EPS,absolute_underflow_guard=TINY,exact_origin_independent=float(exact),origin_ball_radius=float(ans.r[0]),symmetry_exact=True,base_weighted_monomial_bounds=base)
print(json.dumps(result,indent=2),flush=True)
(Path(__file__).parent/'QUINTIC_SHIFT_BASE.json').write_text(json.dumps(result,indent=2)+'\n')
