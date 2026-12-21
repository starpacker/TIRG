"""A single component of the original dynamic remainder. Does not price the rest."""
from fractions import Fraction as F
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
d=here.parent
def read(tag):return json.loads((d/(tag+'.json')).read_bytes())
def low(x):
    n=x*10**24//1
    return f'{n//10**24}.{n%10**24:024d}' if n>=0 else '-'+low(F(-n,10**24))
def run():
    ref=read('../goal03_sigma/budget')['calibration']
    k=F(read('power_tail/checked')['K00_lower'])
    old=F(read('static_tail/checked')['same_statistic_inversion']['K00_lower'])
    loss=F(ref['signed_loss'][1])
    j=F(read('face_lag/local')['full']['sector_upper'])
    assert old-loss<j<k and j<F(read('free_mean/combined')['sector_upper'])
    base=read('diagonal_force/table')
    assert base['conditional_failure_including_comparisons']=='0.01540271827514'
    return dict(scope='3D stationary continuous A, one development box, h=.004',
      normalization='E[O_Sigma]/h^2',K00_lower=low(k),signed_loss_upper=ref['signed_loss'][1],
      six_zero_dynamic_upper=low(j),K00_minus_six_lower=low(k-j),
      partial_lower=low(k-j),previous_K00_partial_lower=low(old-j),
      unpriced='J_stat + H_h - K00 + J_dyn_except_six',remaining_lower=None,
      full_sign=None,KL_A_lower='0',conditional_failure_including_comparisons=base['conditional_failure_including_comparisons'],
      new_physical_draws=0,confirmation=False,gate_D=False,reopen=False)
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
