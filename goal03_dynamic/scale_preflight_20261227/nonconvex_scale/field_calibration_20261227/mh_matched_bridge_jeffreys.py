"""Matched hidden conditional Jeffreys price for original R3 fixed drive.
No new random events. Two accepted physical increments at each interior frame;
retain common hidden overlap and midpoint truncation, not total observed KL.
"""
from itertools import product
from fractions import Fraction as F
from mpmath import iv
from pathlib import Path
from functools import lru_cache
import math,json
iv.dps=60;R=iv.mpf
h=R('.001');g=R('.02');tv=R('.000000006421563');Z=R('.62632568')
N=123;K3=45;nu=R('.000224')
w=[v for v in product(range(-3,4),repeat=3)if sum(i*i for i in v)<=9];K={v:9*sum(i*i for i in v)for v in w}
def rat(q):return R(q.numerator)/q.denominator
def up(x,n=24):
 s=10**n;f=F(int((x*s).b)+1,s);assert rat(f)>x;return f
def norm_R(p):
 r=R('1.8')+iv.sqrt(R('3.24')+12*p)
 return r*(iv.exp(R('.3')*r-r*r/24)/Z)**(R(1)/p)
def chi1(p):return R(math.prod(range(1,p,2)))**(R(1)/p)
def chi2(p):return R(2**(p//2)*math.factorial(p//2))**(R(1)/p)
def G3(p):return iv.sqrt(p*(46+norm_R(p//2)))
def Gmode(p,q):return iv.sqrt((p-1)*(q+norm_R(p//2))) # complex norm via two real coords /sqrt2
def operator_norms(k):
 cn=F();dn=F();ds=[]
 for i in (k,tuple(-a for a in k)):
  for l in w:
   m=tuple(a-b for a,b in zip(i,l))
   if m not in K:continue
   cc=F(1,25)*(K[i]-K[l]);dd=F(1,50)*(K[l]+K[m]-K[i])
   cn+=cc**2/F(1+K[m]);dn+=dd**2;ds.append((dd**2,1+K[m]))
 return cn,dn,ds
def price(k):
 cn,dn,ds=operator_norms(k)
 assert dn>0 and cn>0
 def C(p):return chi1(p)*iv.sqrt(rat(cn))
 def DG(p):return iv.sqrt(sum(rat(d2)*Gmode(p,q)**2 for d2,q in ds))
 def B(p):return C(p)+h*DG(p)
 # Conditional x: A3=-hG3 + sqrt(h) eta3. H independent? yes under passive.
 # Exact noncentral Gaussian moment, not independent of x.
 AG4=(h**4*G3(4)**4+8*h**3*G3(2)**2+8*h*h)**R('.25')
 AG8=h*G3(8)+iv.sqrt(h)*chi2(8)
 BG4=B(8)*G3(8)
 # conditional ||B^T A3||_4 via Gaussian fourth moment, joint bounds of B, G.
 MA4=(h**4*BG4**4+6*h**3*BG4**2*B(4)**2+3*h*h*B(4)**4)**R('.25')
 # Conditional on A3, the hidden Gaussian noise eta_perp is independent.
 # E||P3 Df_eta^* A3||² = ||A3||² * dn/2 (plane isotropy).
 W4=iv.sqrt(rat(dn)/2)*AG4
 M4=MA4+g*K3*AG8**2
 v4=(M4**4+6*h*M4**2*W4**2+3*h*h*W4**4)**R('.25')
 phi4=3**R('.25')*iv.sqrt(h)*v4
 # P_mh -> H(.55) path likelihood L2 ≤ exp(.55), full old true path TV.
 raw2_H=iv.exp(R('.55'))*phi4**2
 cap=R('.5')
 # Three local branches: min hidden subprobabilities, conditional Jeffreys ≤
 # 0.5 of respective truncated second moments, q path reversed identical.
 per=raw2_H+cap*cap*tv
 cost=3*per
 def A3(p):return h*G3(p)+iv.sqrt(h)*chi2(p)
 @lru_cache(None)
 def phi(p):
  m=h*B(2*p)*G3(2*p)+iv.sqrt(h)*chi1(p)*B(p)+g*K3*A3(2*p)**2
  v=m+iv.sqrt(h)*chi1(p)*iv.sqrt(rat(dn)/2)*A3(p)
  return iv.sqrt(h)*chi1(p)*v
 def tail(c0):
  opts=[(F(1),0)]
  for p in range(2,34,2):
   m=iv.exp(R('.55')/p)*phi(2*p)
   if p==2:m=min(m.b,iv.sqrt(raw2_H).b)
   bound=3*(m/R(c0))**p+tv
   if bound<1:opts.append((up(bound),p))
  v,p=min(opts)
  return {'clip':float(c0),'tail_any_three_true_upper':min(1.,float(v)),'moment_order':p}
 return {'curl_HS_sq_passive_upper':float(up(rat(cn))),'pure_gaussian_Df_HS_sq':float(up(rat(dn))),'A3_4_upper':float(up(AG4)),'MA4_upper':float(up(MA4)),'M4_upper':float(up(M4)),'W4_upper':float(up(W4)),'v4_upper':float(up(v4)),'passive_phi4_upper':float(up(phi4)),'H_phi2_upper_per_frame':float(up(raw2_H)),'clip_abs_local_logratio':float(cap.b),'matched_truncated_Jeffreys_upper_three_nat':float(up(cost)), 'tail_table':[tail(t)for t in ['.025','.05','.075','.1','.15','.2','.25','.3','.4','.5','.75','1.0']]}
if __name__=='__main__':
 a=price((1,2,0));b=price((2,1,0))
 assert a==b, (a,b)
 out={'scope':'original R3 fixed-drive conditional matched-hidden truncated interior Jeffreys upper; excludes unmatched support, endpoint hidden measure and global observed KL; no new random events','A_and_B':a}
 print(json.dumps(out,indent=2));(Path(__file__).parent/'MH_MATCHED_BRIDGE_JEFFREYS_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
