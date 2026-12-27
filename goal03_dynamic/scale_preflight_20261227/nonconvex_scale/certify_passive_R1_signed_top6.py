"""Exact independent multiset count and rational final tightened unchanged-Hodge error fees."""
from fractions import Fraction as F
from decimal import Decimal as D
from math import isqrt
from pathlib import Path
import json,numpy as np
here=Path(__file__).resolve().parent
def sqrtup(x,Q=10**12):return F(isqrt(x.numerator*Q*Q//x.denominator)+1,Q)
def run():
 K=[(a,b,c)for a in range(-3,4)for b in range(-3,4)for c in range(-3,4)if a*a+b*b+c*c<=9]
 # Independent complete homogeneous generating function, ascending rank updates
 # add any number of the current retained modes; exact int64 counts.
 dp=np.zeros((7,37,37,37),dtype=np.int64);dp[0,18,18,18]=1
 for k in K:
    src=[];dst=[]
    for a in k:
       src.append(slice(max(0,-a),min(37,37-a)));dst.append(slice(max(0,a),min(37,37+a)))
    for n in range(1,7):dp[(n,*dst)]+=dp[(n-1,*src)]
 count=sum(int(dp[6,18+a,18+b,18+c])for a,b,c in K)
 a=json.load(open(here/'passive_hodge_R1_gaussian_m175.json'),parse_float=D);b=json.loads((here/'passive_hodge_R1_top6_exact.jsonl').read_text().splitlines()[-1],parse_float=D);c=json.loads((here/'passive_density_conditional_normalizer.json').read_text())
 assert count==b['raw_words']==b['orbit_multiplicity_sum']
 s=sum(F(x)+F(1,10**12)for x in a['upper_ranks'][:3])*(1+F(1,10**6))+F(b['rank6_upper'])+F(1,10**12)
 density=F(c['density_sup_upper_rational']);z=sqrtup(s*density);B=F(431,1000);assert z<B;Z=sqrtup(density)
 load=lambda name:json.loads((here/name).read_text())
 refs=[F(load('certify_fixed_witness_joint_M0.json')['reference_residual_upper']),F(load('certify_fixed_witness_M1_scalar_finish.json')['reference_residual_upper']),F(load('fixed_witness_scalar_source_bound.json')['gradient_upper'])]
 fees=[B*Z*x for x in refs]
 out=dict(scope='unchanged Hodge trial strict population upper: independent multiset count, signed top6, conditional Jensen normalization, repriced frozen scalar reference fees',raw_words=count,orbits=b['orbits'],old_bound=.508,new_bound_rational=str(z),new_bound=float(z),rounded_bound=str(B),gamma_sum_upper=str(s),density_sup_upper=float(density),density_sqrt_upper=str(Z),M0_fee_upper=float(fees[0]),M1_fee_upper=float(fees[1]),source_fee_upper=float(fees[2]),known_scalar_subtotal_upper=str(sum(fees)),subtotal_display=float(sum(fees)),old_subtotal=9.1296702e-6)
 (here/'certify_passive_R1_signed_top6.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
