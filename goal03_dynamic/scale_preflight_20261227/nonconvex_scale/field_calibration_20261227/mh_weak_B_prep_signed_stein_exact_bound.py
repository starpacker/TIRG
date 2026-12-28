"""Covariance price on frozen trial h×F via exact cross and charge Gram bound."""
import json,math,os
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations
import numpy as np
from mh_augmented_direction_covariance import W
from mpmath import iv
iv.dps=40;I=iv.mpf
def diag(name,n):
 a=defaultdict(lambda:defaultdict(float));m=0
 for l in Path(name).read_text().splitlines()[1:]:
  p=l.split();d=int(p[0]);
  if d!=n:continue
  t=tuple(map(int,p[1:1+d]));v,ab=map(float,p[6:8]);norm=(abs(v)+1e-6*ab)**2*math.prod(math.factorial(k)for k in Counter(t).values())*(1+1e-6);m+=norm
  for r in range(1,min(3,d)+1):
   for q in combinations(t,r):a[r][q]+=norm
 return m,a
def main():
 h,hd=diag('MH_PREP_SIGNED_H_STEIN_EXACT.txt',3);f,fd=diag('MH_PREP_SIGNED_F_EXACT.txt',5);out=I(h)*I(f)*I('1.000001');parts=[float(out.b)]
 for r in range(1,4):
  c=defaultdict(lambda:I(0))
  for t,v in hd[r].items():
   if t not in fd[r]:continue
   charge=tuple(sum(int(W[i,j])for i in t)for j in range(3));c[charge]+=iv.sqrt(I(v)*I(fd[r][t]))*I('1.000001')
  u=sum(z*z for z in c.values());out+=u;parts.append(float(u.b))
 p=json.load(open('MH_WEAK_B_PREP_SIGNED_STEIN_EXACT_PRODUCT.json'));rows=p['rows'];lo=next(r for r in rows if r['degree']==0)
 var=sum(I(str(r['upper']))*I('1.000001')for r in rows if r['degree']!=0)+out
 mu=I(str(lo['mean']));er=I(str(lo['mean_ab']))*I('1e-6');sd=iv.sqrt(var);cv=I(os.environ.get('TIRG_PREP_CV','.3509560911962083'))
 low=mu-er-cv*sd;high=mu+er+cv*sd
 res=dict(scope='frozen preparation h_trial×F_trial, Gaussian signed guarded moment/CV diagnostic; trial coefficient construction and h,K residual separate',high_no_cross_parts=parts,gaussian_mean=float(mu.mid),gaussian_mean_guard=float(er.b),gaussian_sd_upper=float(sd.b),actual_gibbs_signed_lower=float(low.a),actual_gibbs_signed_upper=float(high.b))
 print(res);Path('MH_WEAK_B_PREP_SIGNED_STEIN_EXACT_BOUND.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':main()
