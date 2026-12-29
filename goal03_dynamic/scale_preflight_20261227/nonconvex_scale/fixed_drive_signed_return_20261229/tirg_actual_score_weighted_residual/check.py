from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import combinations_with_replacement
from functools import lru_cache
from math import factorial,isqrt
import json,contextlib,io
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_passive_gram_all/bochner.py'
e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('N=len(pairs);ia=')[0],e)
W=e['W'];WS=e['WS'];add=e['add'];neg=e['neg'];sub=e['sub'];s=e['s'];PL=e['PL'];PU=e['PU']
K=lambda k:9*sum(i*i for i in k)
m=F(5,2);a=lambda k:K(k)+m
d=1-m+sum(s(k)for k in W)/2
def c(k,l):
 q=neg(add(k,l))
 if k not in WS or l not in WS or q not in WS:return F(0)
 return F(2*(K(l)-K(k)))/(a(k)+a(l)+a(q))
def normcoef(roots,coeff):
 z=coeff*coeff
 for r,n in Counter(roots).items():z*=factorial(n)*s(r)**n
 return z
def gp(p):
 p0=(0,0,0)
 const=F(0);rank2=F(0);rank4=F(0);sumc=F(0)
 for k in W:
  l=sub(p,k)
  if l not in WS:continue
  C=c(k,neg(p));sumc+=C*s(l)/2
  if p==p0:const+=d*C*s(k)
 seen=set()
 for k in W:
  l=sub(p,k)
  if l not in WS:continue
  r=tuple(sorted((k,l)))
  if r in seen:continue
  seen.add(r)
  # d sum ordered c(k), plus common sum ordered from rank3 contraction.
  coef=d*sum(c(x,neg(p))for x in set(r)) + sumc*len(set(r))
  rank2+=normcoef(r,coef)
 for k,l,j in combinations_with_replacement(W,3):
  q=sub(sub(sub(p,k),l),j)
  if q not in WS or q<j:continue
  r=(k,l,j,q)
  coeff=sum(c(sub(p,x),neg(p))for x in r)
  for n in Counter(r).values():coeff/=factorial(n)
  rank4+=normcoef(r,coeff)
 return const*const,rank2,rank4
def orbit(p):return tuple(sorted(map(abs,p)))
counts=Counter(orbit(p)for p in W)
def gap_even(p):
 if p==(0,0,0):return 0 # mean possibly nonzero
 v=max(map(abs,p));return 9*sum(map(abs,p))+max(2,v+v%2)
out={};weighted=F(0);unweighted=F(0);ranktot=[F(0)]*3;zero=None
for p,n in sorted(counts.items()):
 ns=gp(p);z=sum(ns)
 for i,v in enumerate(ns):ranktot[i]+=n*v
 if p==(0,0,0):zero=ns
 weighted+=n*z/(K(p)+1+gap_even(p));unweighted+=n*z
 out[str(p)]={'count':n,'gauss_norm_sq':[float(v)for v in ns],'weight':K(p)+1+gap_even(p)}
D=F('9.665')
# code residual is delta_mu M - delta_gamma M; true score error grad is negative projected residual.
meanlo=meanhi=F(0)
for k in W:
 coeff=a(k)*c(k,(0,0,0))
 lo,hi=PL[k]-s(k),PU[k]-s(k)
 if coeff<0:lo,hi=hi,lo
 meanlo+=coeff*lo;meanhi+=coeff*hi
alpha=(meanlo+meanhi)/2 # add alpha X0 to Gaussian scalar score
meanfee=((meanhi-meanlo)/2)**2
# true R0 variance bounded by Gaussian upper density times nonconstant chaos norm.
weighted_centered=D*(weighted-sum(zero)+(zero[1]+zero[2])/3)+meanfee
def sqrtup(x,L=10**10):return F(isqrt(x.numerator*L*L//x.denominator)+1,L)
assert D*unweighted<F('7.355')**2 and D*weighted<F('3.948')**2
assert weighted_centered<F('2.3')**2
print(json.dumps({'direct_true_full_residual_norm_upper':float(sqrtup(D*unweighted)),
 'actual_Gaussian_current_zero_mean_iv':[float(meanlo),float(meanhi)],'shift_exact':str(alpha),
 'centered_shifted_score_L2_upper':float(sqrtup(weighted_centered)),
 'exact_shifted_score_error_sq_upper':str(weighted_centered),'all_guards':True,
 'scope':'exact stationary actual score residual Gaussian primitive differential; actual density transfer and charge denominator',
 'by_orbit':out,'weighted_gamma_norm_sq':float(weighted),'unweighted_gamma_norm_sq':float(unweighted),
 'actual_score_error_L2_sq_upper':float(F('9.665')*weighted),'actual_score_error_L2_upper':float((float(F('9.665')*weighted))**.5)},indent=2))
