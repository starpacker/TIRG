"""Original zero-field passive two-dimensional energy matrix refinement, exact arithmetic."""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
here=Path(__file__).resolve().parent
def sqrtup(v):
 Q=10**30
 return F(isqrt(v.numerator*Q*Q//v.denominator)+1,Q)
def run():
 d=json.loads((here/'original_R3_passive_two_scale_gap.json').read_text());a=1/F(d['conditional_marginal_curvature_constant']);l=F(d['high_gap']);M=F(d['ratio_upper']);c=(1+M)/l;b2=a*M/l
 eig=(a+c+sqrtup((a-c)**2+4*b2))/2;gap=F('2.04731739');assert 1/eig>=gap
 g=F('.431');e=F('.302');assert gap*e*e>g*g
 r=F('2.671486258946599e-6');G=gap+1;pg=F('1.532e-6');ps=F('.877e-6');assert G*pg*pg>r*r and G*ps>r
 m0=F('8.579512195e-7')*e/g;m1=F('1.475550388e-6')*e/g;source=F('5.194336201e-6');total=m0+m1+source
 a0=F(json.loads((here/'canonical_orbit_score_seven_cell_certificate.json').read_text())['sum_upper']);b0=F(json.loads((here/'canonical_mixed_orbit_gradient_grid_certificate.json').read_text())['sum_upper'])
 out=dict(scope='original only, mathematical 2x2 matrix gap refinement and scalar error pricing, current 7 score cells and complete R1; no actual sign',matrix_diag=[str(a),str(c)],matrix_offdiag_square=str(b2),eigenvalue_upper=str(eig),gap_lower=str(gap),even_gap_lower=str(G),centered_scalar_cap=str(e),gradient_cap=str(g),psi_gradient_upper=str(pg),psi_scalar_upper=str(ps),known_M0_M1_source_upper=str(total),known_display=float(total),active_partial_upper=str((a0+b0)*e),active_partial_display=float((a0+b0)*e))
 (here/'original_R3_passive_matrix_repricing.json').write_text(json.dumps(out,indent=2)+'\n');print(out['known_display'],out['active_partial_display'])
if __name__=='__main__':run()
