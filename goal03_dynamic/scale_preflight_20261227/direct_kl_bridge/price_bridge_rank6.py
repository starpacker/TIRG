from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
here=Path(__file__).resolve().parent
grid=10**30
def sq(x):
 n=isqrt(x*grid*grid//1);return F(n+(n*n<x*grid*grid),grid)
def down_sqrt(x):
 return F(isqrt(x*grid*grid//1),grid)
def up(x):
 n=-((-x*10**24)//1);return f'{n//10**24}.{n%10**24:024d}'
T=F('.016');e=F('.006555103724023863318')/2
p4=sq(sq(F('.000344668521833286191881429')))
r4=F('.090017006694736353710');chi=p4+r4/2
# Full-current moment available from U² central moments plus old density radius.
flux=json.load(open('/tmp/tirg-active/goal03_dynamic/density_prefix/flux.json'))
sig=F('.4251917227372341');m=F(flux['mean']);v=F(flux['var']);v4=F(flux['m4'])
# μ E (U²)^2 ≤ m² + 2m σ sqrt(var) + var + σ sqrt(central fourth)
U4=sq(sq(m*m+2*m*sig*sq(v)+v+sig*sq(v4)))
full=U4+chi
out={}
for c in (10,100,1000,10000):
 out[str(c)]=dict(correction_clip=up(chi**2/(4*c)),correction_reverse_error_norm=up(e+chi**2/(4*c)),direct_kl_fee=up(T*(e+chi**2/(4*c))**2),full_clip=up(full**2/(4*c)),direct_KL_fee_full_clip=up(T*(e+full**2/(4*c))**2))
A=F('1.67380404268264e-8')
# Engineering only: resolution allocation 6.6% of leading coefficient.
target=down_sqrt(A*F('.066')/T)
ret=dict(scope='direct conditional KL bridge remainder fee only, reference likelihood unpriced; diagnostic resolution uses OU leading coefficient',chiL4=up(chi),U_L4=up(U4),full_reference_vL4=up(full),caps=out,illustrative_model_error_norm_target=up(target),current_e_over_target=up(e/target))
(here/'price_bridge_rank6.json').write_text(json.dumps(ret,indent=2)+'\n')
print(json.dumps(ret,indent=2))
