"""Odd part of the original normalized strongly-convex nu3 comparison potential."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from math import factorial as fac,comb,ceil
from collections import Counter
from itertools import combinations
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'mass_score_response'))
from form_moments import fh,hd,O,multi,wc,four,mass,ur,fmt,add
from form_moments import U as GRID
def main():
 B=[[Counter()for _ in range(d+1)]for d in range(4)];E=Counter()
 for W,size in fh.reps():
  n=len(W)
  if n not in (1,3):continue
  d=n-1;k=fh.neg(W[0]);H=W[1:]
  C=hd.e0 if d==0 else hd.g(k,*H)
  p=fh.P(k,H)
  z=(C+p)/n
  add(B,E,n,W,z*fac(n)/multi(W),size)
 H=[[{p:F(z,GRID*mass.orbits(p)*comb(d,l))for p,z in row.items()}for l,row in enumerate(level)]for d,level in enumerate(B)]
 N={p:mass.orbits(p)for level in H for row in level for p in row}
 g2=sum(E.values());g4=four.fourth(H,N)
 sig=F('.396')
 # centered odd polynomial, zero Gaussian mean
 mu2=g2+sig*ur(sum(g4[1:]))
 out=dict(scope='fixed nu3 centered Gaussian odd comparison potential excluding radial stabilization',gamma2=fmt(g2),gamma4=fmt(sum(g4)),nu3_L2=fmt(ur(mu2)),rank=[fmt(E[i])for i in range(4)])
 print(out,flush=True);(here/'reference_odd.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
