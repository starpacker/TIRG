"""Directed R5 actual Gibbs bbar control error from matched Gaussian L4 and L2 density."""
from pathlib import Path
from mpmath import iv
from math import nextafter,inf
import json
from fractions import Fraction as F
from math import factorial
iv.dps=50;I=iv.mpf;P=Path(__file__).parent
d=json.loads((P/'fn_field_R5_density/R5_CONDITIONAL_BL.json').read_text())
q0=next(r for r in d['rows'] if r['target']=='29078145815721927/10000000000000000' and r['step']=='1/200')
q=json.loads((P/'fn_field_R5_density/R5_NESTED_BL_1000.json').read_text())['row']
assert q['target']==q0['target'] and q['L2_density_upper']<q0['L2_density_upper']
x=json.loads((P/'R5_PASSIVE_CONDITIONAL_BBAR_CHARGE_L4_EXACT_A.json').read_text())
from passive_conditional_bbar_gaussian_exact import keys,ivf
m=F(q['target']);ex=json.loads((P/'R5_PASSIVE_TWO_SCALE_GAP_CERTIFICATE.json').read_text())['exact'];B0=F(ex['cross_B0']);B1=F(ex['cross_B1'])
K=[9*sum(i*i for i in k)for k in keys(5)]
beta4=iv.sqrt(iv.sqrt(I(105)))*ivf(sum(F(k)/(F(k)+m)for k in K))
xbeta4=iv.sqrt(iv.sqrt(I(3)))*iv.sqrt(ivf(1/m))*beta4
weighted_beta4=iv.sqrt(ivf(B0)*beta4**2+ivf(B1)*xbeta4**2)
g0=F(8930491573653433,576460752303423488)
gtrue=I('0.02')*iv.sqrt(I(3)/5)
gfee=abs(gtrue-ivf(g0))*weighted_beta4
assert float(gfee.b)<1e-12
rows=[]
for r in x['rows']:
 assert r['reference_mass']==q['target']
 # g floating implementation vs algebraic .02 sqrt(3/5): conservative entirely negligible 1e-12
 err=iv.sqrt(I(str(nextafter(q['L2_density_upper'],inf))))*(I(str(nextafter(r['weighted_L4_envelope'],inf)))+gfee)
 old=iv.sqrt(I(str(nextafter(q0['L2_density_upper'],inf))))*(I(str(nextafter(r['weighted_L4_envelope'],inf)))+gfee)
 rows.append(dict(held=r['held'],actual_center_discrepancy_L2_upper=nextafter(float(err.b),inf),previous_single_group_upper=nextafter(float(old.b),inf),gaussian_L4=r['weighted_L4_envelope'],density_L2=q['L2_density_upper']))
out=dict(scope='strict actual R5 even passive Gibbs exact conditional source centering error for fixed polynomial control, no final residual moment or KL/scale certificate',g_binary_vs_algebraic_weighted_L4_fee_upper=nextafter(float(gfee.b),inf),rows=rows)
print(out);(P/'R5_PASSIVE_CONDITIONAL_BBAR_TRANSFER.json').write_text(json.dumps(out,indent=2)+'\n')
