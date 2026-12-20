"""Propagate signed interval endpoints without assuming independence of events."""
from pathlib import Path
from decimal import Decimal as D
import json
here=Path(__file__).resolve().parent
def read(name):
    return json.loads((here/name).read_bytes(),parse_float=D)
def delta(a,b):
    return [str(D(a[0])-D(b[1])),str(D(a[1])-D(b[0]))]
def main():
    assert __debug__
    previous=read('../goal03_final/error_budget.json')
    old=previous['physical_laws']
    v=read('velocity.json')
    edge=read('edge_review/checked.json')
    review=read('review/audit.json')
    assert review['ranks_verified']==2970
    assert D(v['middle']['physical_F_abs_upper'])<242
    assert D(v['A']['rms_upper'])<D('1.223')
    assert abs(D(edge['baseline']['M2'])-D(v['B']['second_upper']))<D('1e-20')
    assert D(edge['improved']['M2'])<D('.00105107')
    mean=D(edge['cold_mean_input'])
    assert 2*mean**2/D(edge['improved']['M2'])>=D('3.36305e-9')
    B='0.00000000336305'
    assert D(B)<=D(edge['improved']['KL_lower'])
    laws={}
    for key,ss in [('A',['0','.021881']),('B',[B,'.021798'])]:
        item=old[key]
        h,u=item['I_h_start'],item['I_0_start']
        assert list(map(D,delta(u,h)))==list(map(D,item['time_step_0_start_minus_h_start']))
        laws[key]=dict(I_h_start=h,I_0_start=u,I_0_ss=ss,
          time_step_0_start_minus_h_start=delta(u,h),initial_0_ss_minus_0_start=delta(ss,u),
          direct_0_ss_minus_h_start=delta(ss,h))
    cold=read('../goal03r3/cold/checked.json')
    w=D('.000091')
    assert max(cold['basic']['risk']['union'])<D('.000628633')
    joint=D(previous['sampling_and_selection']['combined'])+w
    sigma=read('../goal03_sigma/budget.json')
    return dict(baseline='66a2947',gate_D=False,reopen=False,physical_new_draws=0,confirmation_opened=False,
        camera_A_stationary=dict(F_abs_upper='242',RMS_upper='1.223',
            physical_far_single_Y0_6_abs_upper=read('coupling/products.json')['centered_Y0']['one_channel'],
            curvature_loss_tail_abs_after_8=read('current/price.json')['loss_tail_abs_upper_by_lookback']['8'],
            integrated_loss_before_8=None,signal_sign=None),
        camera_B_stationary=dict(mean_lower=str(mean),M2_upper=edge['improved']['M2'],
            lower_improvement_factor_floor=int(D(B)/D(old['B']['I_0_ss'][0]))),
        sampling=dict(ten_family_upper=str(w),B_stationary_joint_upper=str(w+D('.000628633')),
            three_laws_and_ten=str(joint),
            with_curvature=str(joint+D(sigma['sampling']['conditional_static_failure_upper'])),
            guards='iid auxiliary Gaussians, old static and numerical conditions; the tabulated family only'),
        physical_laws=laws,
        scope='nats per original film. ss uppers recovered from goal03r4/steady.py. KL endpoints for starts inherited unchanged. No signed A lower.')
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
