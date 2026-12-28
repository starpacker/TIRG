from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
p=root/'fn_field_active_bc_calibration_price/active_bc_score_price.py'
ns={'__file__':str(p)};exec(compile(p.read_text().split('Z={')[0],str(p),'exec'),ns);globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
M0={():m,(O,):F(1)}
mu,var=meanvar(M0)
lo,hi,center=g4price(M0)
lo=max(lo,mu-sigma*rt(var));hi=min(hi,mu+sigma*rt(var))
assert lo>0
# original H0 fixed r=u=1 ; exact centered drift coefficient m/2, mass 1+m²/2, field −m−m³/6
out={'mean_original_X0':{'lo':fl(lo,False),'hi':fl(hi),'exact_lo':str(lo),'exact_hi':str(hi),'g4_center':fl(center)},
     'centered_cubic_gradient_coefficient':{'lo':fl(-hi/2,False),'hi':fl(-lo/2)},
     'centered_mass':{'lo':fl(1+lo*lo/2,False),'hi':fl(1+hi*hi/2)},
     'centered_field':{'lo':fl(-hi-hi**3/6,False),'hi':fl(-lo-lo**3/6)},
     'scope':'Original true stationary continuous R3 H0 r=u=1 g=.02 density-ball only; algebraic reparam of same distribution, no physical new field'}
print(out)
(Path(__file__).parent/'MEAN_SOURCE_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
