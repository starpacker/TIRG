"""Exact consistency lower bound and relative Gaussian KL upper from certified active δ intervals."""
from pathlib import Path
from fractions import Fraction as F
import json,hashlib
p=Path(__file__).parent/'ACTIVE_BC_SCORE_PRICE.json'
x=json.load(open(p));zlo=F(x['Z_interval'][0])
for r,k in zip(x['rows'],[18,45]):
    Pmax=F(r['P_interval'][1]);halfhi=F(r['exact']['half_div_upper'])
    zlo=max(zlo,2*(1/Pmax-k-1-halfhi))
def fmt(v,up=False,n=12):
    scale=10**n
    a=-((-v.numerator*scale)//v.denominator)if up else v.numerator*scale//v.denominator
    return f'{a//scale}.{a%scale:0{n}d}'
x['Z_lower_from_active_delta_nonnegativity']=fmt(zlo)
x['Z_lower_exact']=str(zlo)
kl=F()
for r,k in zip(x['rows'],[18,45]):
    Pmin,Pmax=map(F,r['P_interval']);halflo=F(r['exact']['half_div_lower'])
    d=max(F(0),F(k)+1+zlo/2-1/Pmin+halflo)
    r['delta_score_lower_with_consistency']=fmt(d)
    hi=F(r['exact']['delta_score_upper'])
    r['hidden_score_variance_mean_upper']=fmt(2*hi,True)
    r['P_delta_relative_fisher_half_upper']=fmt(Pmax*hi,True)
    kl+=Pmax*hi
x['actual_bc_latent_marginal_KL_to_matched_product_Gaussian_upper']=fmt(kl,True)
x['actual_bc_latent_marginal_KL_upper_exact']=str(kl)
C=Path('recovery_archives/collab/TIRG_Phase03_mixing')
O=Path('tirg_original_ca938c0/goal03_dynamic')
for f in [C/'base/357.json',C/'base/density_mark_center/mass_checked.json',C/'rg/transfer_check.md',C/'partner/FINITE_GAP_OVERLAP_ZH.md',O/'hodge_force/check.py',O/'density_history_filter/moments.py',O/'density_prefix/tail.json']:
    x['input_shas'][str(f)]=hashlib.sha256(f.read_bytes()).hexdigest()
p.write_text(json.dumps(x,indent=2)+'\n')
print('actual EZ lower',x['Z_lower_from_active_delta_nonnegativity'])
print('joint matched product Gaussian KL upper',x['actual_bc_latent_marginal_KL_to_matched_product_Gaussian_upper'])
for r in x['rows']:print(r['mode'],r['delta_score_lower_with_consistency'],r['hidden_score_variance_mean_upper'],r['P_delta_relative_fisher_half_upper'])
