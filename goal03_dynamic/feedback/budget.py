"""Keep preparation and time discretization separate from stationary KL."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'channel'))
from account import F,dec,contrast,read,json

def update(old,bounds):
    tab=old['camera_KL_nats']
    for s,v in tab.items():
        x,y=map(F,v['I_0_ss'])
        a,b=bounds[s]
        assert x<=a<b<=y
        v['I_0_ss']=[dec(a),dec(b)]
        for key,l in [('initial_0_ss_minus_0_start','I_0_start'),('direct_0_ss_minus_h_start','I_h_start')]:
            j,k=map(F,v[l])
            v[key]=[dec(a-k),dec(b-j)]
        j,k=map(F,v['I_0_start'])
        r,t=map(F,v['I_h_start'])
        assert list(map(F,v['time_step_0_start_minus_h_start']))==[j-t,k-r]
    law={k:contrast(tab['A'][k],tab['B'][k]) for k in ('I_h_start','I_0_start','I_0_ss')}
    for k in ('I_h_start','I_0_start'):assert old['contrast_log_A_minus_twice_log_B'][k]==law[k]
    old['contrast_log_A_minus_twice_log_B']=law
    return old

def run():
    old=read('channel/account')
    bound=read('feedback/refined')
    new=update(old,{s:(F(old['camera_KL_nats'][s]['I_0_ss'][0]),F(bound[s]['chord']['upper'])) for s in 'AB'})
    del new['centered_ten_leg_only']
    new['six_zero_sector_only']=read('score_apply/account')['sector_upper']
    new['conditional_failure_including_comparisons']=dec(F(new['conditional_failure_upper'])+F('.000042'))
    assert not new['gate_D'] and not new['reopen'] and not new['confirmation']
    return new
if __name__=='__main__':print(json.dumps(run(),indent=2))
