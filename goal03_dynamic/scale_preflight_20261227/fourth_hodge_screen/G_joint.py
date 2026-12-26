"""Exact outward joint momentum marginals of G, by independent cubic orbit labels."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from math import comb,factorial as fac,ceil
from collections import Counter,defaultdict
here=Path(__file__).resolve().parent
ROOT=Path('/tmp/tirg-active/goal03_dynamic');sys.path[:0]=[str(here.parent/'visible_stein_third'),str(ROOT/'density_hodge_second')]
from conditional_lift import fh,hd,S,O,multi,wc,total,combinations
import mass
U=10**45
def main():
 B=defaultdict(Counter)
 for W,size in fh.reps():
  e=len(W)-1;k=fh.neg(W[0]);H=W[1:]
  C=(hd.e0 if k==O else F()) if e==0 else hd.e1 if e==1 else hd.g(k,*H) if e==2 else F(-1,6) if e==3 else F()
  p=C+fh.P(k,H)+S[W]
  if not p:continue
  for j in set(W):
   R=list(W);R.remove(j);R=tuple(R);coef=p*fac(e)/multi(R)
   v=ceil(U*size*coef*coef*wc(R)/fac(e))
   for f in range(e+1):
    for A in combinations(R,f):
     P=mass.label(total(A))
     for c in range(f+1):
      for X in combinations(A,c):B[e,f,c][P,mass.label(total(X))]+=v
 G=json.load(open(here.parent/'visible_stein_third/G_bins.json'))
 G=[[{tuple(p):F(v)*n for p,v,n in row}for row in a]for a in G]
 out={}
 for (e,f,c),b in B.items():
  D=Counter();E=Counter();z=F(1,U*comb(e,f)*comb(f,c));row=[]
  for (P,V),v in sorted(b.items()):
   m=v*z;D[P]+=m;E[V]+=m;row.append([list(P),list(V),str(m)])
  assert D==G[e][f] and E==G[e][c], (e,f,c,max(abs(D[p]-G[e][f].get(p,0))for p in D))
  out[f'{e},{f},{c}']=row
 (here/'G_joint.json').write_text(json.dumps(out,separators=(',',':')))
 print('PASS',len(out),'joint tables; marginal checks against original outward G bins; cells',sum(len(b)for b in B.values()),flush=True)
if __name__=='__main__':main()
