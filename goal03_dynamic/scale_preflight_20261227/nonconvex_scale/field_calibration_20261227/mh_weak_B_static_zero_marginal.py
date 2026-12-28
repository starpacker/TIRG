"""Exact two-replica upper for marginal Gibbs density (zero mode integrated).
Only static frozen one-edge T; no propagation or physical acquisition.
"""
from fractions import Fraction as F
from collections import defaultdict
from math import nextafter,inf
from mpmath import iv
import json
from pathlib import Path
from mh_weak_B_short_time_refine import wick_mom
from mh_weak_B_short_time_selection import tri,fcoef,W,K
iv.dps=50
def I(x):
 x=F(x);return iv.mpf(x.numerator)/iv.mpf(x.denominator)
def up(x):return nextafter(float(x.b),inf)
def low(x):return nextafter(float(x.a),-inf)
# The chosen static T polynomial depends on exactly 122 nonzero modes.
assert len(set(i for t in tri for r in t for i,j,c in fcoef[r])|set(i for t in tri for r in t for i,j,c in fcoef[r] for i in (j,))|set(i for t in tri for i in t))==122
assert all(int(K[i])>0 and int(K[j])>0 for t in tri for r in t for i,j,c in fcoef[r])
# Source target a=1.8. Existing exact lower Z_a and true mean rejection upper.
a=F(18,10);Zlo=I('0.9037998246297136');rmax=I('.0664526566644');m=1-rmax
nz=[i for i in range(len(W))if K[i]>0];modes=[tuple(map(int,p))for p in W]
def eval(b,c):
 s={i:1/(F(int(K[i]))+b)for i in nz};S=sum(s.values());s2=sum(v*v for v in s.values());t=1/c;V=S+t
 A=(a+b-2)/2;B=(c-1)/2;d=A*S+2*B*t-V*V/4
 # change Gaussian nonzero precision b and independent zero precisions c,c.
 pre=I(a/c)
 for i in nz:pre*=iv.sqrt(I((F(int(K[i]))+a)/(F(int(K[i]))+b)))
 # Shared nonzero field phi; independent scalar zero modes u,v.
 # E[(phi+u)^4/24 +(phi+v)^4/24] = V²/4.
 # Wick degree2 Y2=(A−V/2)(||phi||²−S)+(B−V/4)(:u²:+:v²:).
 v2=2*((A-V/2)**2*s2+2*(B-V/4)**2*t*t)
 conv=defaultdict(F)
 for i,x in s.items():
  p=modes[i]
  for j,y in s.items():
   q=modes[j];key=tuple(p[k]+q[k]for k in range(3));conv[key]+=x*y
 nn=sum(x*x for x in conv.values())
 cv=dict(conv)
 for i,x in s.items():cv[modes[i]]=cv.get(modes[i],F(0))+2*t*x
 cv[(0,0,0)]=cv.get((0,0,0),F(0))+t*t
 # Fourth chaos covariance: Cov(:X(x)^4:,:X'(y)^4:)=4! C_nz(x−y)^4
 # and same-copy covariance uses C_nz+t.
 v4=(sum(x*x for x in cv.values())+nn)/12
 # radial max: U4(X)+U4(X') >= (R+u²)^2+(R+v²)^2 by spatial Jensen.
 # maximize A R + B(u²+v²)-[(R+u²)^2+(R+v²)^2]/24 over R/u²/v²>=0.
 maxY=3*max(A,2*B,F(0))**2;L=maxY-d;assert L>0
 kap=(iv.exp(I(L))-1-I(L))/I(L)**2
 E2=pre*iv.exp(I(d))*(1+kap*I(v2+v4))
 # Eν marginal w = Z_a. p=E_zero[w(1−r)]/Z ≤ E_zero[w]/Z.
 # Eν p>=m and Eν p²<=E2/Zlo². T independent zero mode exact.
 sec=E2/Zlo**2;cv2=sec-1
 mean,var=wick_mom(a,finite_damping=True)
 # Lower expression monotonic in m since mean positive.
 accept=m*I(mean)-iv.sqrt(I(var))*iv.sqrt(sec-m*m)
 return dict(nonzero_tilt=str(b),zero_tilt=str(c),mean_log_tilt=float(d),variance2=float(v2),variance4=float(v4),max_centered_log=float(L),marginal_second_upper=up(E2),marginal_CV_upper=up(iv.sqrt(cv2)),accepted_static_T_lower=low(accept))
# Frozen parameters obtained by analytic-bound grid evaluation only (no physical data).
rows=[eval(F(14,5),F(23,10)),eval(F(29,10),F(47,20)),eval(F(27,10),F(9,4))]
out=dict(scope='strict zero-mode-marginal accepted-static T only for frozen one-edge damping weights; no actual four-step or Gate D',rows=rows,best=max(rows,key=lambda r:r['accepted_static_T_lower']))
Path('MH_WEAK_B_STATIC_ZERO_MARGINAL.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
