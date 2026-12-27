"""Sharper passive gap via the two-dimensional energy matrix, field calibration only."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
here=Path(__file__).resolve().parent
def sqrtup(v):
 Q=10**30
 return F(isqrt(v.numerator*Q*Q//v.denominator)+1,Q)
def run(R):
 d=json.loads((here/f'R{R}_passive_two_scale_gap.json').read_text());a=1/F(d['conditional_marginal_curvature_constant']);ly=F(d['high_gap']);M=F(d['ratio_upper']);c=(1+M)/ly;b2=a*M/ly
 eig=(a+c+sqrtup((a-c)**2+4*b2))/2;G=F(int(1/eig*10**8),10**8)
 out=dict(scope='exact conditional variance 2x2 matrix sharper gap for fixed passive field candidate, no active statement',R=R,matrix_diag=[str(a),str(c)],offdiag_squared=str(b2),eigenvalue_upper=str(eig),gap_lower=str(G),gap_display=float(G))
 (here/f'R{R}_passive_two_scale_matrix_gap.json').write_text(json.dumps(out,indent=2)+'\n');print(out['R'],out['gap_display'])
if __name__=='__main__':
 for R in [4,5]:run(R)
