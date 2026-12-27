"""Exact passive gap and conditional Jensen tail at new frozen R5 mass.
No samples or arrow measurements. Never overwrites prior candidate certificates.
"""
import json
from pathlib import Path
from passive_two_scale_gap import run
from passive_two_scale_matrix_gap import sqrtup,F
from passive_conditional_jensen_tail import bound
def main():
    r='-1.7469919641889482'
    d=run(5,r,'5.50');a=1/F(d['conditional_marginal_curvature_constant']);ly=F(d['high_gap']);M=F(d['ratio_upper']);c=(1+M)/ly;b2=a*M/ly
    eig=(a+c+sqrtup((a-c)**2+4*b2))/2;G=F(int(1/eig*10**8),10**8)
    e=dict(scope='exact two-scale energy matrix lower gap at new frozen R5 passive static candidate only',r=r,matrix_diag=[str(a),str(c)],offdiag_squared=str(b2),eigenvalue_upper=str(eig),gap_lower=str(G),gap_display=float(G))
    Path('R5_new_passive_two_scale_gap.json').write_text(json.dumps(d,indent=2)+'\n')
    Path('R5_new_passive_two_scale_matrix_gap.json').write_text(json.dumps(e,indent=2)+'\n')
    # Outward-rounded conservative decimal (0.00000001 below positive gap).
    g=str(float(G)-1e-8);assert F(g)<G
    res=bound(5,r,'.5',g);Path('R5_new_passive_conditional_jensen_tail.json').write_text(json.dumps(res,indent=2)+'\n')
    print('G',float(G),'density',res['density_display'],'center',res['center_display'],[(x['window'],x['g_tail_display'])for x in res['rows']])
if __name__=='__main__':main()
