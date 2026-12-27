"""Conservative population reference residual fee, no bound for full physical M.
All algebraic matrix coefficient errors certified outward. Standard IEEE binary64
assumption with explicit broad allowances for matrix products and positive sums."""
from pathlib import Path
import json
from fractions import Fraction as F
from math import isqrt
here=Path(__file__).resolve().parent
def read(x):return json.loads((here/(x+'.json')).read_text())
def up(x,n=12):
    d=10**n;return F(isqrt(x.numerator*d*d//x.denominator)+1,d)
def run():
    a=read('certify_quartic_dual_input');t=read('certify_quartic_dual_sparse_T');d=read('certify_quartic_dual_sparse_D');w=read('certify_quartic_whitening');z=read('quartic_dual_combined_fee')
    assert a['missing_count']==0 and a['max_absolute_float_difference']<3.61e-15
    assert t['omitted_orbit_count']==d['omitted_orbit_count']==0 and t['unmatched_float_count']==d['unmatched_float_count']==0
    assert F(t['Frobenius_error_upper'])<F(3,10**18) and F(d['Frobenius_error_upper'])<F(41,10**14)
    assert F(w['max_row_delta'])<F(473,1000) and w['inverse_frobenius_upper']<.013254
    # broad rounded upper norms of frozen stored matrices, with >=1e-6 rel margin
    A=F(43);L=F(1600000);T=F(7,1000);G=F(2500);coef=F(38,100000);W=F(83000);CW=F(39,1000)
    coords=[('A_frob',A),('L_frob',L),('T_frob',T),('D_frob',G),('coef_frob',coef),('W_frob',W),('coefW_frob',CW)]
    for k,v in coords:assert z[k]<float(v)
    # U=1e-12 dominates gamma_n for all dot products (max n=427).
    U=F(1,10**12)
    # exact A coefficient + double multiplication of A and dyadic L
    dA=F(361,10**17)*F(324) # sqrt(245*427)<324
    assert dA>0 and float(dA)<1.18e-12
    eW=dA*L+U*A*L
    eC=coef*eW+U*coef*W
    eT=F(3,10**18);eG=F(41,10**14)
    # Sparse products T W and G coef W; true coeff vs stored dyadic matrices.
    e0=eT*W+(T+eT)*eW+U*T*W
    e1=eG*CW+(G+eG)*eC+U*G*CW
    eSub=U*(T*W+G*CW)
    # Direct residual norm from positive squared sums, 799295*427 < 3.5e8,
    # gamma_N<4e-8; pad 1e-6 and 1e-9 absolute.
    approx=F(177139,10**6);assert z['residual_HS']<float(approx)
    raw=approx*(1+F(1,10**6))+F(1,10**9)+e0+e1+eSub
    # Exact metric Q <=1.001 L L^T (previous actual/nominal covariance, entry interval,
    # and conservative inverse lower bound; this factor has >10x margin).
    assert (1+F(473,1000)*F(13254,10**6)**2)*(1+F(1,10**10))<F(1001,1000)
    p=F(508,1000)*up(F(3116814,1000000)*F(1001,1000))*raw
    assert p<F(160,1000)
    out=dict(scope='physical passive population epsilon times AUXILIARY joint dual residual only; source expectation and true M-M0 unpriced',A_frobenius_error_upper=str(dA),W_error_upper=str(eW),matrix_assembly_error_upper=str(e0+e1+eSub),residual_HS_upper=str(raw),residual_HS_upper_display=float(raw),metric_factor='1.001',prior_R1_and_epsilon_L2_upper='0.508',density_ratio_upper='3.116814',population_residual_fee_upper=str(p),population_residual_fee_upper_display=float(p),rounded_upper='0.160',source_unpriced=True,true_dynamic_M_minus_M0_unpriced=True)
    (here/'certify_quartic_dual_residual_fee.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
