"""Recompute the endpoints from the same frozen camera. Keep the signs of both differences."""
from pathlib import Path
from decimal import Decimal as D
import json
base=Path(__file__).resolve().parents[1]
def read(key):
    return json.loads((base/key).read_bytes(),parse_float=D)
def diff(a,b):
    return [str(D(a[i])-D(b[1-i])) for i in range(2)]
def make():
    assert __debug__
    t=read('budget.json')
    E=read('edge2/checked.json')
    F=read('local/local.json')
    u=read('energy/trial.json')
    b=D('2.22073e-8')
    assert D(E['KL_lower'])>=b
    m2=sum(map(D,E['components']))**2+sum(map(D,E['sensor']))
    assert abs(m2-D(E['M2']))<D('1e-21')
    assert 2*D(t['camera_B_stationary']['mean_lower'])**2/m2>b
    assert D(F['F_abs_upper'])<D('57.311')
    assert D(u['static_part_lower'])>D('3.88218e-6')
    t['baseline']='357809c'
    t['camera_A_stationary'].update(F_abs_upper='57.311',loss_abs_upper='57.420',
        trial_static_lower=u['static_part_lower'],signed_remainder=None)
    x=t['camera_B_stationary']
    x['M2_upper']=E['M2']
    old=read('../goal03_final/error_budget.json')['physical_laws']['B']['I_0_ss'][0]
    x['lower_improvement_factor_floor']=int(b/D(old))
    B=t['physical_laws']['B']
    B['I_0_ss'][0]=str(b)
    for ell in t['physical_laws'].values():
        ell['initial_0_ss_minus_0_start']=diff(ell['I_0_ss'],ell['I_0_start'])
        ell['direct_0_ss_minus_h_start']=diff(ell['I_0_ss'],ell['I_h_start'])
    return t
if __name__=='__main__':
    print(json.dumps(make(),indent=2))
