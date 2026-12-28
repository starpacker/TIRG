"""Actual Fourier passive Gibbs short-time weak direction witness, Gaussian-algebra bound.
Original finite-h 64-step protocol is NOT replaced. No physical acquisition."""
from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import permutations,product
from math import factorial,sqrt,nextafter,inf
from mpmath import iv
import numpy as np,json
from pathlib import Path
from mh_augmented_direction_covariance import W,K,Q,ix
iv.dps=40;I=iv.mpf
def fi(v):return I(v.numerator)/v.denominator
def bounds(z):return [float(z.a),float(z.b)]
C=tuple(F(x)for x in ('-.32214523903207487','.055769820959041455','-.9450461216465383'))
Cam=[(1,0,0),(1,1,0),(-2,-1,0)]
tri=[]
for per in permutations(range(3)):
 for sig in product((-1,1),repeat=3):
  M=np.eye(3,dtype=int)[list(per)]*np.array(sig)[:,None]
  t=tuple(ix[tuple(M@np.array(p))]for p in Cam)
  if t not in tri:tri.append(t)
fcoef=defaultdict(list)
for p,a in enumerate(W):
 for q,b in enumerate(W):
  k=ix.get(tuple(a+b))
  if k is not None:
   c=F(-9*int(a@b),50)
   if c:fcoef[k].append((p,q,c))
def wickify(t,s):
 # unnormalized Fourier coordinates; derivative contractions use physical variance s.
 out=defaultdict(F)
 def rec(left,remain,c):
  if not left:out[tuple(sorted(remain))]+=c;return
  p=left[0];rec(left[1:],remain+(p,),c)
  for i,q in enumerate(left[1:]):
   if p+q==122:rec(left[1:i+1]+left[i+2:],remain,c*s[p])
 rec(t,(),F(1));return out
def calc(c):
 s=[1/(F(int(k))+c)for k in K];raw=defaultdict(F);wgt=[2*x-sum(C)for x in C]
 for tt in tri:
  for l,r in enumerate(tt):
   p,q=tt[(l+1)%3],tt[(l+2)%3]
   for i,j,val in fcoef[r]:
    t=tuple(sorted((p,q,i,j)));raw[t]+=wgt[l]*val/len(tri)
 pol=defaultdict(F)
 for t,v in raw.items():
  for u,k in wickify(t,s).items():pol[u]+=v*k
 mean=pol.pop((),F(0));var=F(0)
 for t,co in pol.items():
  norm=F(factorial(len(t)))
  # Wick monomial norm is product multiplicity factorial, not full factorial generally
  norm=F(1)
  for n in Counter(t).values():norm*=factorial(n)
  for k in t:norm*=s[k]
  var+=co*co*norm
 # Gaussian second moment of density weight analytic via upper radial bound,
 # with Wick third-order lower for Z.
 z=sum(s);b=(c-1)/2-z/4;d=(c-1)*z/2-z*z/8
 sp=defaultdict(F);tt=defaultdict(F)
 for i,p in enumerate(W):
  for j,q in enumerate(W):
   k=tuple(p-q);sp[k]+=s[i]*s[j];tt[k]+=s[i]**2*s[j]
 h2=sum(x*x for x in s);h3=sum(x**3 for x in s)
 y2=2*b*b*h2+sum(v*v for v in sp.values())/24
 y3=8*b**3*h3-3*b*b*h2*h2+b*sum(tt[k]*sp[k]for k in sp)-sum(v**3 for v in sp.values())/8
 zlo=iv.exp(fi(d))*fi(1+y2/2+y3/6)
 L=F(3,2)*(c-1)**2-d;kapp=(iv.exp(2*fi(L))-1-2*fi(L))/(4*fi(L)**2)
 up1=iv.exp(2*fi(d))*(1+4*kapp*fi(y2))
 ups=[up1]
 for j in range(0,30):
  t=F(j,40)
  if 2*t>=c:continue
  val=iv.exp(fi(3*(c-1-t)**2))
  for q in s:val/=iv.sqrt(1-2*fi(t*q))
  ups.append(val)
 up=min(ups,key=lambda x:float(x.b));cv2=up/zlo**2-1
 err=iv.sqrt(fi(var)*cv2)
 return dict(c=float(c),gaussian_mean=float(mean),gauss_sd=sqrt(float(var)),CV_upper=nextafter(float(iv.sqrt(cv2).b),inf),conditional_sign_lower=nextafter(float((fi(mean)-err).a),-inf),conditional_sign_upper=nextafter(float((fi(mean)+err).b),inf),ntri=len(tri))
if __name__=='__main__':
 rows=[calc(F(j,10))for j in range(12,41)];out=dict(scope='actual physical quartic Gibbs short-window h→0 coefficient, Gaussian comparison; not original finite-h or Gate D',rows=rows)
 (Path(__file__).parent/'MH_WEAK_B_SHORT_TIME_SELECTION.json').write_text(json.dumps(out,indent=2)+'\n')
 print('best',max(rows,key=lambda z:z['conditional_sign_lower']));print('mean at c2.8',rows[16])
