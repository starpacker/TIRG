"""Three laws and the independent rate and short-time controls."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'rates'))
from table import up,dec,read,contrast
def run():
    data=read('rates/table')
    bounds=read('damped/solved')
    for i,r in data['camera_KL_nats'].items():
        new=bounds[i]
        lo,prev=map(F,r['I_0_ss'])
        hi=F(new['short_upper'])
        assert lo<hi<prev
        r['I_0_ss']=[dec(lo),dec(hi)]
        data['path_fraction_upper'][i]=up(hi/F(data['whole_path_KL'][0]))
        for k,key in [('initial_0_ss_minus_0_start','I_0_start'),('direct_0_ss_minus_h_start','I_h_start')]:
            a,b=map(F,r[key])
            r[k]=[dec(lo-b),dec(hi-a)]
        t=new['long']
        # Both values are rounded independently toward zero.
        assert abs(F(t['loss_fraction'])*F(data['V'][1])-F(t['actual_gap']))<F(2,10**17)
        data['rate'][i].update(stationary_KL_per_T_upper=t['absolute_cap'],
                            whole_minus_visible_per_T_lower=t['actual_gap'],
                            fraction_upper=dec(1-F(t['loss_fraction'])))
    data['contrast_log_A_minus_twice_log_B']['I_0_ss']=contrast(*(data['camera_KL_nats'][i]['I_0_ss'] for i in 'AB'))
    data['six_zero_sector_only']=read('shifted/combine')['full']['sector_upper']
    assert not any(data[s] for s in ('new_physical_draws','gate_D','confirmation','reopen'))
    return data
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=2))
