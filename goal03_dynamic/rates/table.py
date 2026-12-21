"""One fixed camera. Keep the signed differences and the three physical laws separate."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'channel'))
from account import read,dec,contrast
from math import ceil
def up(x):return dec(F(ceil(x*10**18),10**18))
def run():
    d=read('joint/table')
    t=read('strong_control/checked')
    u=read('strong_control_review/checked')
    rate=read('record/transfer')
    ratio=read('lsi_ratio/check')
    assert ratio['ratio_upper']==1550
    d['rate']={}
    for s,r in d['camera_KL_nats'].items():
        j=t['five'][s]
        assert j['prior']==r['I_0_ss'][1]
        hi=F(u[s]['short']['upper'])
        assert hi<F(j['upper'])<F('.0069')
        lo=F(r['I_0_ss'][0])
        r['I_0_ss']=[dec(lo),dec(hi)]
        d['path_fraction_upper'][s]=up(hi/F(d['whole_path_KL'][0]))
        for k,key in [('initial_0_ss_minus_0_start','I_0_start'),('direct_0_ss_minus_h_start','I_h_start')]:
            a,b=map(F,r[key])
            r[k]=[dec(lo-b),dec(hi-a)]
        g=t['gap_from_actual'][s]
        assert F(g['decrease_lower'])<=F(u[s]['actual']['decrease_down'])
        assert F(t['per_time'][s]['upper'])>=F(u[s]['absolute']['rate'])
        d['rate'][s]=dict(stationary_KL_liminf_lower='0' if s=='A' else rate['KL_per_time_lb'],
                           stationary_KL_per_T_upper=t['per_time'][s]['upper'],
                           whole_minus_visible_per_T_lower=dec(F(g['decrease_lower'])),
                           fraction_upper=g['fraction_upper'])
    d['contrast_log_A_minus_twice_log_B']['I_0_ss']=contrast(*(d['camera_KL_nats'][s]['I_0_ss'] for s in 'AB'))
    d['six_zero_sector_only']=read('strong_score/combine')['full']['sector_upper']
    assert not any(d[s] for s in ('new_physical_draws','gate_D','confirmation','reopen'))
    return d
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=2))
