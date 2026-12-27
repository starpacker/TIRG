"""Deterministic lower on true fixed-drive interior direction derivative
using Gaussian real-basis curl contractions, actual gate rejection upper and
inherited full-path clock tails. No physical samples."""
from fractions import Fraction as F
from itertools import product
from mpmath import iv
from pathlib import Path
import math,json
iv.dps=60;R=iv.mpf
h=R('.001');g=F(1,50);k=(2,1,0);N=123;nu=F(8251551286086683,36893488147419103232)
w=[v for v in product(range(-3,4),repeat=3)if sum(i*i for i in v)<=9]
K={v:9*sum(i*i for i in v)for v in w};idx={v:i for i,v in enumerate(w)}
opp=lambda v:tuple(-x for x in v);sub=lambda a,b:tuple(i-j for i,j in zip(a,b))
def rat(x):return R(x.numerator)/x.denominator
def up(x,n=24):
 z=10**n;f=F(int((x*z).b)+1,z);assert rat(f)>x;return f
def low(x):return -up(-x)
# real orthonormal basis: nonzero mode x_k=(r+i*u)/sqrt2; zero x0 real
# C row has no m=0 term, so only possible sqrt scaling is from zeta column.
basis={};realK=[0];basis[(0,0,0)]=[(0,1,0)]
for v in w:
 if v<opp(v):continue
 if not any(v):continue
 j=len(realK);realK.extend([K[v],K[v]])
 basis[v]=[(j,1,0),(j+1,0,1)];basis[opp(v)]=[(j,1,0),(j+1,0,-1)]
assert len(realK)==123
def real_bilinear(k):
 M={}
 for l in w:
  m=sub(k,l)
  if m not in K:continue
  z=2*g*(K[k]-K[l])
  if not z:continue
  assert any(m)
  for i,ir,ii in basis[m]:
   for j,jr,ji in basis[l]:
    v=z*(ir*jr-ii*ji)
    if v:M[i,j]=M.get((i,j),F())+v
 # output sqrt2 Re; m nonzero, if l0 scale1 else 1/sqrt2
 V={};cols={}
 for (i,j),v in M.items():cols.setdefault(i,[]).append((j,v))
 for i,rs in cols.items():
  for j,v in rs:
   for l,u in rs:V[j,l]=V.get((j,l),F())+v*u/F(1+realK[i])
 sc2=lambda j:F(1)if j==0 else F(1,2)
 tr=sum(v*sc2(j)for (j,l),v in V.items()if j==l)
 tr2=sum(v*v*sc2(j)*sc2(l) for (j,l),v in V.items())
 # x and zeta independent centered Gaussians, real one output conditional gaussian
 # full pair fourth = 8/3 real fourth by phase rotation.
 return tr,tr2,8*(tr*tr+2*tr2)
def lower_c(k):
 # ER prior upper 3.36944 old 023 same archive, valid for coordinate Hessian mean.
 total=F();Dsum=F();DG2=R(0)
 for kk in (k,opp(k)):
  for l in w:
   m=sub(kk,l)
   if m not in K:continue
   cc=2*g*(K[kk]-K[l]);dd=g*(K[l]+K[m]-K[kk])
   total+=cc*cc/(1+K[m]+F('3.36944')/2)
   Dsum+=dd*dd
   DG2+=rat(dd*dd)*(1+K[m]+R('3.36944')/2)
 return total,Dsum,DG2
def main():
 tr,tr2,F4=real_bilinear(k);CL,Dsum,DG2=lower_c(k)
 # P(reject)≤sqrt(.008767/2) (old original MALA gate proof), union two.
 rej=2*iv.sqrt(R('.008767')/2)
 lead_sq=h*(rat(CL)-iv.sqrt(rat(F4)*rej))
 assert lead_sq>0
 # unconditional proposal corrections: h^1.5 P3 Df_G zeta + h P3 Df_eta zeta
 correction=h**R('1.5')*iv.sqrt(DG2)+h*iv.sqrt(rat(Dsum))
 norm_lower=iv.sqrt(lead_sq)-correction
 assert norm_lower>0
 # upper b(x) fourth norm from old accepted bridge (may use undropped both accept proposal formula)
 # for accepted-only gradient b: prior price used both accepted normal difference incl rejection shift which upper bounds
 # total b on E. Use validated conservative old .160364701 as L4 cap.
 b4=R('.160364701')
 # old full-path clock tail Jensen S(.3)<=4.84062e-7, c=.4, union for forward/back. score thresholds 4.5, raw quadratic variation 2clock, exponential martingale
 bad=2*(R('.000000484062')/R('.03')+2*iv.exp(-R('4.01')**2/(4*R('.33'))))
 # Smooth cutoff in local a,x,b: one at <=5 in L4, zero >=6.
 cutoff_bad=3*iv.exp(R('.3')*25-R(625)/24)/R('.62632568')
 gradgood=norm_lower**2-b4**2*iv.sqrt(bad+cutoff_bad)
 out={'scope':'original passive conditional bridge, true fixed-drive extended path harmonic weight on accepted blocks; if good lower positive gives numeric score numerator not observable KL','Gaussian_real_output_second':float(up(rat(tr))),'Gaussian_two_real_output_fourth':float(up(rat(F4))),'pi_curl_second_lower':float(low(rat(CL))),'rejection_union_upper':float(up(rej)),'leading_gradient_square_lower':float(low(lead_sq)),'correction_norm_upper':float(up(correction)),'passive_gradient_square_lower':float(low(norm_lower**2)),'clock_score_bad_union_upper':float(up(bad)),'good_gradient_square_lower':float(low(gradgood))}
 if gradgood>0:
  # at t=0, a=(F-B)/(F+B) and ∇a=(1-a²)/2 ∇ell.
  # E_m[(∇ell)·∇a 1_E] = E_R[FB/(F+B)||∇ell||² 1_E].
  # F,B≥e^-4.34 on both good score/clock events; harmonic floor half.
  num=rat(nu)/2*iv.exp(-R('4.34'))*gradgood
  out['true_t0_white_Stein_aligned_numerator_lower']=float(low(num))
  out['clock_cut']=.33;out['score_cut']=4.01
  # Compact support ensures actual local score is bounded for all sign/tilt mixtures.
  # ||F||<=648, ||Df||<=216, ||G||<=900, ||DG||<=2300 on local L4<=6.
  # projected physical score for two accepted transitions <1e5, white <1500.
  # v white norm <30, div v<1 including cutoff derivative (<=1.5 sqrt2 sqrt(nu)).
  den=R('2.1e9')
  out['cutoff_bad_union_upper']=float(up(cutoff_bad))
  out['uniform_Stein_denominator_upper']=float(den)
  out['uniform_variational_square_deduction_lower']=float(low(num*num/den) if (num*num/den)>R('1e-24') else 0.)
  # exact small deduction using finer scale; no zero by coarse decimal rounding
  vv=num*num/den
  s=10**48;lo=F(int((vv*s).a)-1,s);assert rat(lo)<vv and lo>0
  out['uniform_variational_square_deduction_lower']=float(lo)
 print(json.dumps(out,indent=2));(Path(__file__).parent/'MH_CURL_PROJECTION_LOWER.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
