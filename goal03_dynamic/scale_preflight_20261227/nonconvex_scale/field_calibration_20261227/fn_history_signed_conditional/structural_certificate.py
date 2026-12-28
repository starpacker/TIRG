"""Exact rational constants and integer neutral-charge audit.
Analytic inequality proof lives in REPORT_SIGNED_NEUTRAL_ZH.md.
Numerical Gibbs moments are expressly NOT certified by this script."""
from fractions import Fraction as F
import pathlib,sys,json,hashlib
import numpy as np
P=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(P.parent))
from static_drift_moment_diagnostic import PARAM,CAM,FieldStrang,H
from static_low_current_witness import CLOSURE
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def lo(x,n=10**12):return F(x.numerator*n//x.denominator,n)
def hi(x,n=10**12):return -lo(-x,n)
def main():
 rows=[]
 for R in (3,4,5):
  src=P.parent/f'R{R}_PASSIVE_TWO_SCALE_GAP_CERTIFICATE.json';o=json.load(open(src));r,u,eta=[F(o['exact'][k])for k in ('r','u','eta')]
  assert r==F(str(PARAM[R][0])) and u==F(R,3)
  M=FieldStrang(R,PARAM[R][0],0,H).model
  keys=[tuple(int(k)for k in q)for q in M.keys];high=[q for q in keys if q!=(0,0,0)]
  assert len(high)==M.N-1 and all(tuple(-v for v in q)in set(keys)for q in high)
  K=[9*sum(v*v for v in q)for q in high];assert min(K)==9 and eta==9+r and eta>0
  closures={}
  for cam in ('A','B'):
   # closure products and radial basis are integer charge-neutral; every
   # nonzero mode has no invariant linear real direction under T^3.
   q=tuple(sum(int(n)*p[j]for n,p in zip(CLOSURE[cam],CAM[cam]))for j in range(3))
   assert q==(0,0,0);closures[cam]=q
  gap=2*eta;cap=1/gap;mid=cap/2;phys=gap/F(R,3)**2
  assert 4*eta*mid==1
  # Exact signed contraction nonzero paired example, general proof uses spectral order.
  # T = cap[[1/2,1/2],[1/2,1/2]] saturates positive offdiag bound;
  # T = cap[[1/2,-1/2],[-1/2,1/2]] saturates negative.
  for s in (-1,1):
   T=[[cap/2,s*cap/2],[s*cap/2,cap/2]]
   assert T[0][0]*T[1][1]-T[0][1]**2==0 and (cap-T[0][0])*(cap-T[1][1])-T[0][1]**2==0
   assert -mid<=T[0][1]<=mid
  rows.append(dict(R=R,r=str(r),u=str(u),N=M.N,high_modes=len(high),min_K=min(K),closure_charges=closures,eta=str(eta),neutral_gap_exact=str(gap),neutral_gap_lower=str(lo(gap)),physical_neutral_gap_exact=str(phys),physical_neutral_gap_lower=str(lo(phys)),compressed_inverse_cap_exact=str(cap),compressed_inverse_cap_upper=str(hi(cap)),signed_mid_and_radius_factor_exact=str(mid),signed_factor_upper=str(hi(mid)),from_certificate_sha256=sha(src),parent_global_gap_exact=o['exact']['gap_lower']))
 out=dict(scope='strict rational constants for structural neutral conditional inverse inequality; no certification of Gibbs QMC moments or actual active dynamic exponent',rows=rows)
 (P/'SIGNED_NEUTRAL_STRUCTURAL_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
 for s in rows:print(s['R'],s['neutral_gap_lower'],s['physical_neutral_gap_lower'],s['signed_factor_upper'])
if __name__=='__main__':main()
