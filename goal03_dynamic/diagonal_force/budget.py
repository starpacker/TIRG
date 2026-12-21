"""Propagate only stationary upper bounds through the original three-law contrast."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
d=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(d/'rates'))
from table import up,dec,read,contrast
def run():
    data=read('shifted/table')
    bounds=read('controlled_tilt/checked')
    for i,r in data['camera_KL_nats'].items():
        t=bounds[i]
        lo,prev=map(F,r['I_0_ss'])
        hi=F(t['five_upper'])
        assert lo<hi<prev
        r['I_0_ss']=[dec(lo),dec(hi)]
        data['path_fraction_upper'][i]=up(hi/F(data['whole_path_KL'][0]))
        for k,key in [('initial_0_ss_minus_0_start','I_0_start'),('direct_0_ss_minus_h_start','I_h_start')]:
            a,b=map(F,r[key])
            r[k]=[dec(lo-b),dec(hi-a)]
        assert F(t['fraction_lower'])*F(data['V'][1])<=F(t['gap_lower'])+F(2,10**17)
        data['rate'][i].update(stationary_KL_per_T_upper=t['rate_upper'],
                            whole_minus_visible_per_T_lower=t['gap_lower'],
                            fraction_upper=dec(1-F(t['fraction_lower'])))
    data['contrast_log_A_minus_twice_log_B']['I_0_ss']=contrast(*(data['camera_KL_nats'][i]['I_0_ss'] for i in 'AB'))
    data['six_zero_sector_only']=read('diagonal_force/combined')['full']['sector_upper']
    assert not any(data[s] for s in ('new_physical_draws','gate_D','confirmation','reopen'))
    return data
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=2))
