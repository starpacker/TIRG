"""Explicit conservative rational paired unmasked t^4 remainder bound."""
from symbolic_leading import prep,qsum,h
from fractions import Fraction as F
from math import prod,factorial
from collections import Counter
import argparse,json
p=argparse.ArgumentParser();p.add_argument('--r',default='2.974');a=p.parse_args();r=F(a.r);P=prep(2,1)
# A, |B| bound, C; B bound via l1 shifts, all nonnegative.
rows=[];delta=F(1,2)
for flow,inp,nr,ne,mult,pat,bits in P:
 kk=[(F(9*s*s),F(18*abs(s)*sum(abs(v)for v in p)),F(9*sum(v*v for v in p)))for s,p in flow];q=[(A,B,C+r)for A,B,C in kk];cuts={m:qsum(q[i]for i in ids)for m,ids in bits.items()}
 for A,B,C in list(q)+list(cuts.values()):
  if A:delta=min(delta,A/(4*(B+C)))
 rows.append((kk,q,cuts,inp,nr,mult,pat))
assert delta<=1
# complex disk rational upper for normalized factors, exponent in t.
def bound(q,inv):
 A,B,C=q
 if A:
  if inv:assert B*delta+C*delta**2<=A/2;return 2,F(2)/A
  return -2,A+B*delta+C*delta**2
 assert not B
 return 0,(1/C if inv else C)
def g_bounds(slow):
 m=len(slow);L=max(slow);v=lambda k:h**(k-1)/factorial(k-1) if k>=1 else F(0)
 G0=v(m);G1=v(m-1)+L*v(m);G2=v(m-2)+2*L*v(m-1)+L*L*v(m)
 return G0,G1,G2
can=Counter();total=F(0);analytic=F(0);moment=F(0);allfast=F(0)
for kk,q,cuts,inp,nr,mult,pat in rows:
 pp=0;base=F(mult,6)
 for i,j in inp:e,z=bound(qsum((kk[i],kk[j])),False);pp+=e;base*=z
 for v in q[nr:]:e,z=bound(v,True);pp+=e;base*=z
 for (pre,post),mp in pat.items():
  e=pp;M=base*abs(mp)
  for m in pre:pw,z=bound(cuts[m],True);e+=pw;M*=z
  fast=[cuts[m]for m in post if cuts[m][0]];slow=[cuts[m][2]for m in post if not cuts[m][0]]
  if not slow:
   assert e>=-4
   lam=min(q[0]for q in fast)/2
   cc=M*h**(len(fast)-1)/factorial(len(fast)-1)*factorial(4)/(lam*h)**4
   total+=cc;allfast+=cc;can['all_fast']+=1;continue
  for f in fast:pw,z=bound(f,True);e+=pw;M*=z
  assert e>=0 and e%2==0
  G0,G1,G2=g_bounds(slow);S=sum((2/q[0]for q in fast),F(0));S2=sum((4/q[0]**2 for q in fast),F(0));
  # normalized analytic leading & first moment. M already includes M0.
  Mb=M*(G0+delta**2*S*G1)
  cc=(2*Mb/delta**(4-e) if e<4 else Mb) # t<=delta/2, paired analytic remainder
  ee=M*(S*S+S2)*(G2/2+G0/h**2+G1/h)
  analytic+=cc;moment+=ee;total+=cc+ee;can[str(e)]+=1
# For integer lattice tail sum |p|^-4 <= C/R via cubic shells; count radius maxnorm j =24j²+2, Euclidean |p|>=j.
# For |p|>R use maxnorm >R/sqrt3. Conservative at R>=4: floor(R/sqrt3)>=R/4, tail <=26/floor(R/sqrt3)<=104/R.
out={'r':str(r),'delta':str(delta),'min_N':str(2/delta),'patterns':dict(can),'C4_exact':str(total),'C4_decimal':float(total),'analytic':float(analytic),'moment':float(moment),'all_fast':float(allfast),'tail_bound_for_R_ge_minN':'104*C4/R','tail_constant_decimal':float(104*total)}
print(json.dumps(out,indent=2))
