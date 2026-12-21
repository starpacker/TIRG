"""Add the selected static terms once, using the physical law throughout."""
from pathlib import Path
from fractions import Fraction as F
import json
here=Path(__file__).resolve().parent
def read(t):return json.loads((here.parent/(t+'.json')).read_bytes())
def down(x):
    n=int(x*10**25//1)
    return ('-' if n<0 else '')+f'{abs(n)//10**25}.{abs(n)%10**25:025d}'
def run():
    assert __debug__
    table=read('signed_caps/checked')
    ph=read('zero_bridge/physical')
    sel=read('a_tri/joint')
    assert sel['unit']=='1e-6' and sel['complement_unpriced']
    old=read('static_bridge/cert')
    assert set(old)==set(sel['tags'])|{'Y','constant','T0'}|{x for x in old if x.startswith('pair')}
    assert len(old)==20 and len(sel['tags'])==7 and ph['number_of_nonconstant_orbits_paid']==12
    s=F(sel['contribution'][0])/10**6
    data={'original':table['ordinary'],**table['additional']}
    gross={k:down(F(v['partial_lower'])+s) for k,v in data.items()}
    assert F(gross['original'])>0 and all(F(x)>0 for k,x in gross.items() if k!='original')
    out=read('b_support/latest')
    assert F(out['camera_KL_nats']['A']['I_0_ss'][0])==0
    return dict(units='E[O_Sigma]/h^2 on the single 3D continuous stationary box',
       baseline_risk_including_comparisons=out['conditional_failure_including_comparisons'],
       supplemented_risk_including_comparisons=table['conditional_failure_including_comparisons'],
       seven_lower=down(s),combined_partial_lower=gross,all_nonconstant_orbits_paid=19,
       unpaid=['T_h outside the constant and 19 nonconstant projections','J_dyn except J6'],
       full_sign=None,movie_table='goal03_dynamic/b_support/latest.json',
       new_physical_draws=0,confirmation=False,reopen=False,gate_D=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
