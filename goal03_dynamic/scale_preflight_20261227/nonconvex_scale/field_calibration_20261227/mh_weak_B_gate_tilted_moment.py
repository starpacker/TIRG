"""Sharper weighted Gaussian tail transfer for the exact signed line estimator.
No physical acquisitions, population sign, or probabilistic certification.
"""
from mh_weak_B_gate_outer_moment import *
import mh_weak_B_gate_outer_moment as outer
import mh_weak_B_one_edge_gate_bound as base

def tilted_bound(b):
 a=F(17,10)
 # Work with unweighted Gaussian nu_b, including true nonlinear source drift.
 # Restore all imported globals on exit so the earlier ledger is unaffected.
 saved=(outer.s,outer.M,outer.cap,base.s,base.M,base.cap)
 sb=[1/(F(int(k))+b) for k in K]
 outer.s=base.s=sb;outer.M=base.M=sum(sb);outer.cap=base.cap=I(1)
 try:
  rows=outer.calc()
 finally:
  outer.s,outer.M,outer.cap,base.s,base.M,base.cap=saved
 dr=I(1)
 for k in K:dr*=fi((F(int(k))+a)/(F(int(k))+b))
 ans=[]
 for row in rows:
  p=row['p']
  C=F(p)*(a-1)+b-a
  # Jensen U4>=||x||^4/24, so maximize C t/2-p t²/24 over t>=0.
  expmax=F(3,2)*max(C,F(0))**2/p
  factor=iv.sqrt(dr)**(I(1)/p)*iv.exp(fi(expmax)/p)/I('.7532717187253563')
  n=I(str(row['physical_line_Lp_upper']))*factor
  fees=[dict(N=N0,bound=up(n*(iv.log(I(1000))/N0)**(1-I(1)/p))) for N0 in (65536,262144,1048576,4194304)]
  ans.append(dict(p=p,b=float(b),unweighted_Lp=row['physical_line_Lp_upper'],density_transfer=up(factor),weighted_Lp=up(n),fees=fees))
 return ans
if __name__=='__main__':
 rows=[]
 for b in (F(17,10),F(2),F(5,2),F(3),F(4),F(5),F(6)):
  r=tilted_bound(b);rows+=r;print(r,flush=True)
 best=[min((r for r in rows if r['p']==p),key=lambda r:r['weighted_Lp']) for p in (2,4,8,12)]
 out=dict(scope='directed weighted-Lp bound for signed line gate derivative under original frozen mathematical Gaussian reference, no acquisitions',rows=rows,best=best)
 (Path(__file__).parent/'MH_WEAK_B_GATE_TILTED_MOMENT.json').write_text(json.dumps(out,indent=2)+'\n')
 print('best',best,flush=True)
