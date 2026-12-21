"""Distinguish all three laws and certify only sufficient residual conditions."""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
import json
from pathlib import Path
here=Path(__file__).resolve().parent
getcontext().prec=58

def load(name):
    return json.loads((here.parent/(name+'.json')).read_bytes())
def d(x):
    return str(D(x.numerator)/D(x.denominator))
def floor(x):
    return d(F(x*10**21//1,10**21))
def main():
    assert __debug__
    old=load('gauge/budget')
    rates=load('hodge/sensor')
    m=load('hodge/flow')
    j=load('hodge_flow/checked')
    q=load('hodge/power')
    assert q['c_lower']==j['c_lower']
    c=load('hodge_force/transfer')['results']
    half=F(c['i_(D-U) H']['physical_norm_upper'])/2
    v=F(m['mu_U_squared_upper'])
    u=F('1.122714')
    assert v<u**2
    table=old['camera_KL_nats']
    for key,row in table.items():
        low=F(0) if key=='A' else F(rates['edge']['KL_lower'])
        high=F(rates[key]['KL_upper'])
        a,b=map(F,row['I_0_ss'])
        assert a<=low<high<b
        row['I_0_ss']=[d(low),d(high)]
        for target,source in [('initial_0_ss_minus_0_start','I_0_start'),('direct_0_ss_minus_h_start','I_h_start')]:
            p,r=map(F,row[source])
            row[target]=[d(low-r),d(high-p)]
    funds=F(load('reachable/account')['reachable']['fit']['static_lower'])
    risk=F(load('weighted/moments')['new_conditional_risk_upper'])
    assert F(old['joint_failure_upper'])==F(load('energy/account')['sampling']['with_curvature'])+risk
    return dict(scope='One fixed 3D box. ss continuous stationary. start as in upstream. Nats.',
        conditional_failure_upper=old['joint_failure_upper'],new_physical_draws=0,
        V=[j['V_lower'],m['mu_U_squared_upper']],c=[q['c_lower'],q['c_upper']],
        whole_path_KL=[d(F('.016')*F(j['V_lower'])),d(F('.016')*v)],
        camera_KL_nats=table,A_witness=dict(trial='reachable fit',
            static_floor=d(funds),direct_L2_sufficient=floor(funds/u),
            centered_L2_multiplier=d(half),conditional_L2_if_center_nonnegative=floor(funds/half),
            center=None,physical_L2=None,sign=None),
        reopen=False,gate_D=False)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
