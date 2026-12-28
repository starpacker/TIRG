"""Exact low response kernels for isolated formal one-loop outer surface classes."""
from fractions import Fraction as F
from pathlib import Path
import json,sys
from math import isqrt
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'tirg_weak_gu_finite_h_ledger'))
from low_vertex_boundary import full,sqrt_iv
from low_triad_kernel import Iv,I1
from zero_channel import boundary_zero
pi=Iv(F(314159,100000),F(314160,100000))
def main():
 out={}
 for m in (F('2.974'),F('2.9078145815721927')):
  drift=Iv(0); rows=[]
  for label,Ke in [('short',9),('long',117)]:
   Ks=(18,45,Ke);Ksum=sum(Ks);a=tuple(F(K-Ksum) for K in Ks)
   rho=[sqrt_iv(k//9) for k in Ks]
   total=sum(rho,Iv(0))
   boundary=[(-pi/18)*(total+x) for x in rho]
   weights=[]
   for i in range(3):
    v=tuple(F(j==i) for j in range(3))
    weights.append(full(m,Ke,tuple(x+y for x,y in zip(a,v)))-full(m,Ke,a)-full(m,Ke,v))
   tri=sum((x*y for x,y in zip(weights,boundary)),Iv(0));drift+=tri
   rows.append({"triad":label,"quadratic_boundary_response":tri.json()})
  qb=F(18)+m;qc=F(45)+m
  # output d_c-d_b=pi/27 (|c|-|b|) after covariance and mobility
  diff=sqrt_iv(5)-sqrt_iv(2)
  factor=I1(2*qb,2*qc)*F(24)/(qb*qc*(qb+qc))
  cov= factor*(pi*F(2,27))*diff
  mob= factor*(-pi*F(1,27))*diff
  cubic=cov+mob
  zero,_=boundary_zero(m)
  total=drift+cubic+zero
  assert total.n < 0
  out[str(m)]={"triads":rows,"quadratic_effective_drift_nonzero_triads":drift.json(),"quadratic_effective_drift_zero_mediated":zero.json(),"direct_cubic_covariance":cov.json(),"mobility_cubic":mob.json(),"net_cubic":cubic.json(),"provisional_complete_outer_surface":total.json(),"sigma_noise_dc_leading":"exact cancellation D_add-2 ell","scope":"formal normal ordered weak g²u outer surface only; full time graph audit needed"}
  print(m,'drift',drift.json()['decimal'],'cov',cov.json()['decimal'],'mob',mob.json()['decimal'],'zero',zero.json()['decimal'],'net',total.json()['decimal'])
 Path(__file__).with_name("SURFACE_LEDGER.json").write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
