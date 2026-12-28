"""Exact Gaussian E[T² ℓ_h²] for original linear-proposal harmonic gate.
Use conditional proposal-noise moment and diagonal Gaussian tilt derivatives.
No physical observations; actual nonlinear ell corrections not included.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import factorial,nextafter,inf
import sys,json,math
sys.path.insert(0,str(Path(__file__).parent.parent))
from mh_weak_B_short_time_selection import W,K,C,tri,fcoef,wickify
from mpmath import iv
iv.dps=45
P=Path(__file__).parent;h=F(1,1000);N=len(K);Q=[1+int(k)for k in K];D=[1-h*q for q in Q];nv=2*h
def pm(a,b):
 return [sum((a[i]*b[j-i]for i in range(j+1)),F(0))for j in range(3)]
def plus(a,b):return [x+y for x,y in zip(a,b)]
def sc(a,c):return [x*c for x in a]
def power(a,n):
 z=[F(1),F(0),F(0)]
 for i in range(n):z=pm(z,a)
 return z
def Traw():
 dr=[1-h*(F(k)+F(17,10))for k in (9,18,45)]
 wc=[C[l]*sum((dr[(l+1)%3]*dr[(l+2)%3])**j*dr[l]**(3-j)for j in range(4))/4 for l in range(3)]
 wgt=[2*x-sum(wc)for x in wc];raw=defaultdict(F)
 for t in tri:
  for l,r in enumerate(t):
   p,q=t[(l+1)%3],t[(l+2)%3]
   for i,j,v in fcoef[r]:raw[tuple(sorted((p,q,i,j)))]+=wgt[l]*v/len(tri)
 return {t:v for t,v in raw.items()if v}
raw=Traw()
def T2_tilt(s,a,const=F(0)):
 # exp(λ const + λΣ a_i x_i x_-i) tilt. Covariance s_i/(1−2λa_i s_i).
 sp=[[v,2*w*v*v,4*w*w*v**3]for v,w in zip(s,a)]
 pol=defaultdict(lambda:[F(0)]*3)
 # Enumerate every internal pairing of quartic raw monomial, exact up to λ².
 def rec(left,remain,c):
  if not left:
   k=tuple(sorted(remain));pol[k]=plus(pol[k],c);return
  i=left[0];rec(left[1:],remain+(i,),c)
  for j,t in enumerate(left[1:]):
   if i+t==N-1:rec(left[1:j+1]+left[j+2:],remain,pm(c,sp[i]))
 for t,c in raw.items():rec(t,(),[c,F(0),F(0)])
 val=[F(0)]*3
 for t,c in pol.items():
  z=pm(c,c)
  for j,n in Counter(t).items():z=sc(pm(z,power(sp[j],n)),factorial(n))
  val=plus(val,z)
 # Gaussian determinant tilt: log Z=λ(const+Σ a_i s_i)+λ² Σ a_i² s_i².
 m=const+sum(w*v for w,v in zip(a,s));n=sum(w*w*v*v for w,v in zip(a,s))
 return pm(val,[F(1),m,n+m*m/2])
def calc(c):
 s=[1/(F(int(k))+c)for k in K]
 # E_η ℓ_h = -h/4[Σ Q²(D²−1)x_i x_-i + nv ΣQ²].
 a=[-h/4*q*q*(d*d-1)for q,d in zip(Q,D)];a0=-h/4*nv*sum(q*q for q in Q)
 z=T2_tilt(s,a,a0);meanpart=2*z[2]
 # Conditional linear proposal variance: (-h/2 Q² D x·η)^2.
 b=[nv*h*h/4*q**4*d*d for q,d in zip(Q,D)]
 z1=T2_tilt(s,b);linpart=z1[1]
 # Conditional centered quadratic η term variance.
 quadvar=2*(h/4)**2*nv**2*sum(q**4 for q in Q)
 quadpart=quadvar*z[0];total=meanpart+linpart+quadpart
 assert min(meanpart,linpart,quadpart)>=0
 def I(x):return iv.mpf(x.numerator)/x.denominator
 def up(z):return nextafter(float(z.b),inf)
 return dict(c=float(c),T2=float(z[0]),weighted_conditional_mean_square=float(meanpart),weighted_linear_noise=float(linpart),weighted_quadratic_noise=float(quadpart),harmonic_weighted_L2_upper=up(iv.sqrt(I(total))),variance_exact=[total.numerator,total.denominator])
if __name__=='__main__':
 rows=[]
 for arg in sys.argv[1:]or['2.3','2.5','2.7','2.9']:
  q=calc(F(arg));rows.append(q);print(q,flush=True)
 (P/'HARMONIC_REJECTION_T.json').write_text(json.dumps(dict(scope='exact weighted harmonic linear-reference gate norm; actual nonlinear drift and quartic gate corrections uncharged',rows=rows),indent=2)+'\n')
