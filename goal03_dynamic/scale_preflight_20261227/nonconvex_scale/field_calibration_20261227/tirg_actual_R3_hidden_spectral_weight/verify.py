from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
p=Path(__file__).resolve().parent.parent/'fn_history_bc_odd_reachability'/'ACTUAL_R3_RAYLEIGH_BOUND.json'
d=json.loads(p.read_text())
ks=[sum(v*v for v in a) for a in product(range(-3,4),repeat=3) if sum(v*v for v in a)<=9]
N=len(ks)
z=sum((F(1,9*k+1) for k in ks),F(0))
lam=1+z/2
x=F(d['x4_upper_rational'])
tri=F(75)+F(3,2)*x
assert N==d['N'] and z==F(d['BL_Z_upper_exact']) and lam==F(d['zero_mode_Rayleigh_upper_exact'])
assert x*x/6+x>=N+4 and tri==F(d['triangle_Rayleigh_upper_rational'])
for name,scaled in [('zero',lam/250),('triangle',tri/250)]:
    low=1-scaled
    corr=1-scaled+scaled**2/2-scaled**3/6
    print(name,'h Rayleigh upper',scaled,'low spectral mass lower',float(low),'one-frame autocovariance lower',float(corr))
assert lam/250==F(d['zero_mode_h_times_upper_exact']) and tri/250==F(d['triangle_h_times_upper_rational'])
