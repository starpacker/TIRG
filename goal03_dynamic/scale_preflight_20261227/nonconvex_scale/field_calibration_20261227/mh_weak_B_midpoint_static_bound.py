"""Sample-free accepted midpoint vs accepted source quartic B witness price.
Exact Fourier Wick derivative tensor norms; true passive accepted edge, directed moment bounds."""
from mh_weak_B_one_edge_gate_bound import *
import math
from math import factorial
from itertools import combinations
def make_T(damped):
 wc=integrated_choice(damped);wg=[2*x-sum(wc)for x in wc];raw=defaultdict(F)
 for t in tri:
  for l,r in enumerate(t):
   p,q=t[(l+1)%3],t[(l+2)%3]
   for i,j,c in fcoef[r]:raw[tuple(sorted((p,q,i,j)))]+=wg[l]*c/len(tri)
 return raw
def derivs(poly,k):
 out=defaultdict(lambda:defaultdict(F))
 for t,c in poly.items():
  for idxs in combinations(range(len(t)),k):
   ds=tuple(sorted(t[j]for j in idxs));u=tuple(t[j]for j in range(len(t))if j not in idxs)
   # derivative of monomial for repeated derivative slots: combinations times multiplicity factorial
   mul=math.prod(factorial(n)for n in Counter(ds).values())
   out[ds][u]+=c*mul
 return out
def hs(der,k):
 n=defaultdict(F)
 for ds,po in der.items():
  mult=F(factorial(k),math.prod(factorial(x)for x in Counter(ds).values()))
  for d,q in normpoly(po).items():n[d]+=mult*q
 return n
def lap(poly):
 out=defaultdict(F);D=derivs(poly,2)
 for t,p in D.items():
  if t[0]+t[1]==122:
   mult=1 if t[0]==t[1]else 2
   for u,c in p.items():out[u]+=mult*c
 return out
def compute(damp):
 T=make_T(damp);D2=derivs(T,2);D3=derivs(T,3);D4=derivs(T,4);p2=lap(T);p4=lap(p2)
 Hs=hs(D2,2);Ts=hs(D3,3);Fs=hs(D4,4);HsTrace=normpoly(p2);TsTrace=hs(derivs(p2,1),1);FsTrace=hs(derivs(p2,2),2);FsTrace2=normpoly(p4)
 # E||D²T||² etc via shifted Gaussian density dominance. Constant tensor norm exact, not charged cap.
 H2=lpnorm(Hs,2);H4=lpnorm(Hs,4);T2=lpnorm(Ts,2);T4=lpnorm(Ts,4);F0=iv.sqrt(fi(Fs[0]));Ftr=iv.sqrt(fi(FsTrace[0]));Ftr2=iv.sqrt(fi(FsTrace2[0]))
 h2tr=lpnorm(HsTrace,2);t2tr=lpnorm(TsTrace,2)
 G4=glp(4);G6=glp(6);G8=glp(8);g2=iv.sqrt(I(int(sum(Q)))+N/2*cap*fi(M))
 # D²T[Δ²] L1: exact conditional Gaussian trace plus fluctuation; use second norm of mixed drift.
 P2=sig**2*iv.sqrt(h2tr*h2tr+2*H2*H2)+2*h*sig*H4*G4+h*h*H2*G4**2
 # D³T[Δ³]: exact pure Gaussian moment; mixed contractions upper via trace bound and HS.
 P3=sig**3*iv.sqrt(6*T2*T2+9*t2tr*t2tr)+3*h*sig**2*iv.sqrt(N+2)*T2*g2+3*h*h*sig*T4*G4**2+h**3*T4*G4**3
 # D⁴T constant: exact pure Gaussian moment; mixed trace contractions dominated by HS or actual trace.
 P4=sig**4*iv.sqrt(24*F0*F0+72*Ftr*Ftr+9*Ftr2*Ftr2)+4*h*sig**3*iv.sqrt(6*F0*F0+9*Ftr*Ftr)*g2+6*h*h*sig**2*iv.sqrt(2*F0*F0+Ftr*Ftr)*g2*g2+4*h**3*sig*F0*G4**3+h**4*F0*G4**4
 err=P2/8+P3/16+7*P4/384
 return dict(damped=damp,Hessian_L2=up(H2),Hessian_trace_L2=up(h2tr),third_deriv_L2=up(T2),fourth_deriv_HS=up(F0),Taylor2_price=up(P2/8),Taylor3_price=up(P3/16),Taylor4_price=up(7*P4/384),accepted_midpoint_diff_upper=up(err))
if __name__=='__main__':
 r=[compute(d)for d in (False,True)];out=dict(scope='strict analytical bounds on actual accepted midpoint-source quartic expectation difference, no samples',rows=r)
 (Path(__file__).parent/'MH_WEAK_B_MIDPOINT_STATIC_BOUND.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
