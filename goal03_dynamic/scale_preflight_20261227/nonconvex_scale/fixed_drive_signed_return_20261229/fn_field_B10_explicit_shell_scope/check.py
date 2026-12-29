"""Exact rational explicit shell width and finite integer mask audit; no physical integrals."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,hashlib,contextlib,io
root=Path(__file__).resolve().parent.parent
src=root/'recovery_archives/collab_signed/TIRG_Phase03_signed/shell/certificate.py'
env={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text(),env)
delta=F(1,25000);retain=F(1,100);hlog=160
# Cube side >=6/7 and <=1, max derivative order<=3 (20), 8 subsets tensor 1d Sobolev.
Mbound=27*20*8
assert Mbound==4320
sublevel=100; d_tail=2*(3*3+1)*Mbound*sublevel
assert d_tail==8640000
# eta>160 tail from e^(−2*160/7) < e^−45 < (10/27)^45; e>2.7 via Taylor.
assert sum(F(1,__import__('math').factorial(n))for n in range(5))>F(27,10)
assert F(2*hlog,7)>45
tail=F(d_tail)*(hlog*hlog+7*hlog+F(49,2))*F(10,27)**45
assert tail<F(1,5000)**2
# fixed archived scalar certificate gives 3.66; Q correction sign ≤0.
a,b,c,lam,m=map(F,['.92','.375','.76','.81','.22'])
assert F('3.66')>1/a+1/(4*b)+4*lam/9+m
assert 16*a/3+2<7
cap=F('3.66')+(2*hlog+7)*delta+F(1,5000)
penalty=F('.5832')*cap**2/(1-retain)
margin=9*(1-delta)**2-1-penalty
assert margin>F('.05')
baremargin=9*(1-delta)**2-1-F('.5832')*cap**2
assert baremargin>F('.1')
rows=[]
for R in range(3,9):
 modes=[k for k in product(range(-R,R+1),repeat=3)if sum(x*x for x in k)<=R*R]
 shell=[k for k in modes if sum(x*x for x in k)>=((1-delta)*R)**2]
 eig=[k for k in modes if sum(x*x for x in k)==R*R]
 width1=[k for k in modes if sum(x*x for x in k)>=(R-1)**2]
 assert shell==eig
 rows.append({'R':R,'full_real_modes':len(modes),'explicit_shell_modes':len(shell),'exact_outer_eigenshell_modes':len(eig),'width1_modes':len(width1),'width1_in_scope':len(shell)==len(width1),'original_mass_status':'r=1 original actual R3' if R==3 else 'not independently calibrated'})
out={'scope':'conditional actual original safe outer-shell pointwise contraction, no new critical mass calibration',
 'delta0_exact':str(delta),'retained_quartic_fraction':str(retain),'cap_exact':str(cap),'penalty_exact':str(penalty),'margin_at_rtilde_minus1_exact':str(margin),'margin_at_rtilde_minus1':float(margin),'bare_margin':float(baremargin),'tail_squared_upper':str(tail),'tail_squared_display':float(tail),'width1_sufficient_R':25000,'R3_to_R8':rows,'scalar_certificate_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'all_guards':True}
print(json.dumps(out,indent=2))
Path(__file__).with_name('LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
