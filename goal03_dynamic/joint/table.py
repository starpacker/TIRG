"""Apply only verified stationary changes and propagate signed log bounds."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'feedback'))
from budget import read,F,dec,update,json

def run():
    up=read('joint/control_kl')
    b=read('b_floor/checked')
    old=read('feedback/budget')
    assert F(b['KL_lower'])*F(b['M2'])<=2*F('1.329436915e-6')**2
    data=update(old,{s:(F(b['KL_lower']) if s=='B' else F(),F(up[s]['chord']['upper'])) for s in 'AB'})
    data['B_witness_M2']=b['M2']
    data['six_zero_sector_only']=read('joint/lag')['sector_upper']
    data['path_fraction_upper']={}
    for s,v in data['camera_KL_nats'].items():
        r=F(v['I_0_ss'][1])/F(data['whole_path_KL'][0])
        data['path_fraction_upper'][s]=dec(F(-((-r*10**12)//1),10**12))
    assert not data['reopen'] and not data['gate_D'] and not data['confirmation']
    return data
if __name__=='__main__':print(json.dumps(run(),indent=2))
