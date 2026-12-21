"""Do not retain the old six-slot price when applying the joint history budget."""
from pathlib import Path
from fractions import Fraction as F
import json
d=Path(__file__).resolve().parents[1]
def read(p):return json.loads((d/(p+'.json')).read_bytes())
def fix(z):
    s=str(abs(z)).zfill(23)
    return ('-' if z<0 else '')+s[:-22]+'.'+s[-22:]
def lo(x):return fix(x*10**22//1)
def hi(x):return fix(-((-x)*10**22//1))
def baseline():
    caps=read('signed_caps/checked')
    credit=F(read('free_mean/account')['six_zero_dynamic_upper'])
    return {k:(F(t['partial_lower'])+credit)*10**6 for k,t in
        {'359':caps['ordinary'],**caps['additional']}.items()}
def run():
    four=read('density_four/post')['bands']['144']['interval']
    peak=read('density_peak/checked')['result']
    assert peak['band']==144
    both=peak['ranges']['inside']['combined']
    joint=[lo(F(four[0])+F(both[0])),hi(F(four[1])+F(both[1]))]
    rows={k:dict(before=lo(x),after=lo(x+F(joint[0])))for k,x in baseline().items()}
    return dict(unit='1e-6 of E O_Sigma/h^2',static=four,history=both,net_new=joint,rows=rows,
        unpriced='other static projections and histories with fewer than five uniform slots',
        full_sign=None,gate_D=False,reopen=False,confirmation=False,new_draws=0)
if __name__=='__main__':print(json.dumps(run(),indent=1))
