"""Sharper zero-cross bound using reduced symmetric-tensor Gram diagonals and momentum blocks."""
from collections import defaultdict,Counter
from itertools import combinations
from math import prod,sqrt,factorial
from fractions import Fraction
from pathlib import Path
import json
import numpy as np
from mh_augmented_direction_covariance import W,K
N=123;s=np.r_[1/(K+1.8),np.repeat(.002,2*N)]
def read(path):
 for l in Path(path).read_text().splitlines():
  p=l.split()
  if len(p)==1:continue
  d=int(p[0])
  if len(p)==6: # MH_QUINTIC_B1_PLOW rows d, three coordinates, val, abs
   t=tuple(map(int,p[1:1+d]));v,a=map(float,p[4:6])
  else:
   z=int(p[1]);a0=[]
   for _ in range(d):a0.append(z&511);z>>=9
   t=tuple(a0[::-1]);v,a=map(float,p[2:])
  yield t,v,a
def diag(path):
 D=defaultdict(lambda:defaultdict(float));norms=defaultdict(float)
 for t,v,a in read(path):
  src=tuple(i for i in t if i<N);d=len(src);h=len(t)-d;grp=(d,h)
  norm=(abs(v)+1e-6*a)**2*prod(s[i]for i in t)*prod(factorial(n)for n in Counter(t).values())*(1+1e-6)
  norms[grp]+=norm
  for r in range(1,min(3,d)+1):
   di=D[grp,r]
   for a in combinations(src,r):di[a]+=norm
 return norms,D
def run():
 Wn,Wd=diag('MH_WEAK_B_GATE_WDIFF_HIGH.txt');Pn,Pd=diag('MH_QUINTIC_B1_PLOW.txt')
 total=defaultdict(float);rows=[]
 for (d,m),wn in Wn.items():
  for (e,h),pn in Pn.items():
   u=wn*pn;ar=[u]
   for r in range(1,min(d,e)+1):
    a=Wd[d,m,r];b=Pd[e,h,r];c=defaultdict(float)
    for tup,va in b.items():
     if tup not in a:continue
     charge=tuple(sum(int(W[k,i])for k in tup)for i in range(3));c[charge]+=sqrt(va*a[tup])
    v=sum(z*z for z in c.values());ar.append(v);u+=v
   total[d+m+e+h]+=u
   rows.append(dict(W=[d,m],P=[e,h],parts=ar,L2=sqrt(u)))
 out=dict(scope='exact tensor identity, guarded diagonal and charge-block numerical display; no-cross only',rows=rows,by_degree={j:sqrt(v)for j,v in total.items()})
 print(out['by_degree'],flush=True);Path('MH_WEAK_B_GATE_WDIFF_NOCROSS.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
