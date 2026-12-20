"""Signed accounting for both cohomologous versions of the A response."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
here=Path(__file__).resolve().parent
def load(p):
    return json.loads((here.parent/p).read_bytes(),parse_float=F)
def out(f,low=True):
    k=f*10**22//1 if low else -((-f)*10**22//1)
    return ('-' if k<0 else '')+str(abs(k)//10**22)+'.'+str(abs(k)%10**22).zfill(22)
def main():
    assert __debug__
    res=load('gauge/two.json')
    a=load('energy/account.json')
    b=load('energy/trial.json')
    p=load('triangle2/cross.json')
    w=load('triangle2/moments.json')['budget']['trial_QA']
    lo,hi=map(F,load('mixed/checked.json')['first_order_interval'])
    other=sum(F(v['retained']) for v in p['terms'].values())+F(w['by_order'][-1][0])
    assert other+F(w['by_order'][0][0])<=F(p['absolute_transfer_upper'])+F('1e-18')
    x,y=map(F,load('gauge/pivot.json')['gaussian'])
    floor=F(b['static_part_lower'])
    funds=F(res['combined_static_lower'])
    assert funds>F('5.11530e-6')
    pressure=[F(load('gauge/'+name+'.json')['outside_two_insertions_L2_lower'])
              for name in ('both','seven','low')]
    total=F(isqrt(sum(t*t for t in pressure)*10**50//1),10**25)
    assert total>funds/F('1.278')
    risk=F(a['sampling']['with_curvature'])+F(load('weighted/moments.json')['new_conditional_risk_upper'])
    return dict(scope='same fixed active continuous stationary law and five frames',
       camera_KL_nats=a['physical_laws'],joint_failure_upper=out(risk,False),
       history_one_channel=load('scalar/checked.json')['best']['cost'],
       trial_without_new_gauge=dict(other_orders_abs_upper=out(other,False),
          true_mu_P=[out(x+lo-other),out(y+hi+other,False)],
          before_dynamic_lower=out(floor+x+lo-other)),
       trial_after_new_gauge=dict(true_mu_Pprime=[res['static_lower'],res['static_upper']],
          before_dynamic_lower=res['combined_static_lower'],
          sufficient_physical_remainder_L2_strict=res['sufficient_L2_strict'],
          comparator_second_order_L2_lower_only=out(total),
          physical_remainder=None,physical_sign=None),
       phase03_reopen=False,gate_D=False)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
