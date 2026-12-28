"""Actual accepted deterministic or centered-bulk P(1) correction, source c2.4.
W antisymmetric swap reduces score to forward f_x·eta, exact. Signed mean +
acceptance weight centered Cauchy; actual y-shift applies to wedge ONLY.
"""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from math import factorial,comb
from mpmath import iv
iv.dps=50;P=Path(__file__).parent
sys.path.insert(0,str(P.parent))
from mh_augmented_direction_covariance import W,K
s=[1/(F(int(k))+F(12,5))for k in K];h=F(1,1000)
def I(q):return iv.mpf(q.numerator)/q.denominator
def up(z):return math.nextafter(float(z.b),math.inf)
def low(z):return math.nextafter(float(z.a),-math.inf)
def zero():return defaultdict(lambda:iv.mpf(0))
def norm(A):return iv.sqrt(sum(v*v for v in A.values()))
# normalized E Gaussian Wick shift operator; exact Fourier convolution max.
modes=[tuple(map(int,k))for k in W];ms=set(modes);S={p:v for p,v in zip(modes,s)};cs=[{(0,0,0):F(1)}]
for j in range(3):
 C=defaultdict(F)
 for p,v in cs[-1].items():
  for q,w in S.items():C[tuple(a+b for a,b in zip(p,q))]+=v*w
 cs.append(C)
Op={};sig=iv.sqrt(I(2*h))
for g in (1,3):
 coef=I(h*sum(s)/2 if g==1 else h/6)/sig
 for r in range(g+1):
  mx=max(v*sum((w for q,w in cs[r].items()if tuple(a-b for a,b in zip(p,q))in ms),F(0))for p,v in cs[g-r].items())
  Op[g,r]=coef*iv.sqrt(I(mx))
def subst(A):
 R=zero()
 for (d,H),v in A.items():
  if H==0:continue
  for g in (1,3):
   for r in range(min(d,g)+1):
    j=d+g-2*r;c=I(F(H*factorial(r)*comb(d,r)*comb(g,r)))*iv.sqrt(I(F(factorial(j)*factorial(H-1),factorial(d)*factorial(H))))
    R[j,H-1]+=v*c*Op[g,r]
 return R
def factor(d,e,r):return I(F(factorial(r)*comb(d,r)*comb(e,r)))*iv.sqrt(I(F(factorial(d+e-2*r),factorial(d)*factorial(e))))
def product(A,B,block):
 Z=zero()
 for (d,H),v in A.items():
  for (e,M),w in B.items():
   b=block[e,M]
   # exact r=0 sym product formula in each independent Gaussian block,
   # Frobenius momentum flattening upper for all nontrivial contractions.
   z=iv.sqrt(sum(comb(d,j)*comb(e,j)*comb(H,k)*comb(M,k)*b[j,k]for j in range(min(d,e)+1)for k in range(min(H,M)+1)))
   Z[d+e,H+M]+=v*z
   for j in range(min(d,e)+1):
    for k in range(min(H,M)+1):
     if j==k==0:continue
     Z[d+e-2*j,H+M-2*k]+=v*factor(d,e,j)*factor(H,M,k)*iv.sqrt(b[j,k])
 return Z
data=json.loads((P.parent/'fn_field_L4/TAYLOR4_COMPARISON.json').read_text())['rows']
cv=iv.mpf(str(math.nextafter(next(r['CV_upper']for r in data if r['target']==2.4),math.inf)))
rho=iv.sqrt(1+cv*cv);ma=1-iv.mpf('.0664526566644');acc=iv.sqrt(rho*rho-ma*ma)
def run(file):
 Q=json.loads((P/file).read_text(),parse_float=F);A={(r['source'],r['noise']):iv.sqrt(I(r['variance']))for r in Q['W']}
 B={(r['source'],r['noise']):iv.sqrt(I(r['variance']))for r in Q['score']}
 block={(r['source'],r['noise']):{(a,b):I(v)for a,b,v in r['B']}for r in Q['score']}
 ref=product(A,B,block);S=zero();V=A
 for j in range(1,6):
  V={k:v/j for k,v in subst(V).items()}
  for k,v in V.items():S[k]+=v
 shift=product(S,B,block)
 mean=I(Q['mean']);mass=I(Q['mean_abs_mass']);ml=mean-iv.mpf('1e-8')*mass;mu=mean+iv.mpf('1e-8')*mass
 minabs=iv.mpf(0) if ml.a<=0<=mu.b else min(abs(ml.a),abs(mu.b));meanabs=max(abs(ml.a),abs(mu.b))
 sd=iv.sqrt(norm(ref)**2-minabs**2)
 # accepted weight p=αD, E p∈[ma,1], Var(p)≤1+CV²−ma².
 refabs=meanabs+acc*sd
 reflo=(ml if ml.a<=0 else ma*ml)-acc*sd
 refhi=(mu if mu.b>=0 else ma*mu)+acc*sd
 shiftmean=sum(v*B.get(k,iv.mpf(0))for k,v in S.items())
 shprice=min((rho*norm(shift)).b,(shiftmean+acc*norm(shift)).b)
 # unconditional actual mean shift can be charged separately or combined with ref.
 totalabs=(refabs+shprice)*I(h/2)
 out=dict(scope='true accepted one-edge P(1) frozen scalar correction, actual y nonlinear shift; no K propagation or varying rejection residual',W_reference_L2_upper=up(norm(A)),W_shift_L2_upper=up(norm(S)),score_L2_upper=up(norm(B)),reference_product_L2_upper=up(norm(ref)),reference_product_mean_interval=[low(ml),up(mu)],reference_sd_upper=up(sd),shift_product_L2_upper=up(norm(shift)),shift_mean_abs_upper=up(shiftmean),acceptance_weight_sd_upper=up(acc),reference_accepted_product_interval=[low(reflo),up(refhi)],actual_correction_interval=[low(I(h/2)*(reflo-shprice)),up(I(h/2)*(refhi+shprice))],actual_correction_abs_upper=up(totalabs))
 print(file,out,flush=True);return out
out={k:run(k+'_WEDGE_CORRECT.json')for k in ('DET','BULK')}
(P/'WEDGE_BOUND.json').write_text(json.dumps(out,indent=2)+'\n')
