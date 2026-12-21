"""Charge the actual six-mode history upper against the signed kernels."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from math import ceil
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'six_defect'))
import reverse as rv
import weighted as wt
def display(x):
    n=ceil(x*10**18)
    return str(n//10**18)+'.'+str(n%10**18).zfill(18)
def run():
    r=wt.read('six/kernel.json')
    static=wt.read('six_static2/checked.json')
    base=wt.read('six_defect/lyap_price.json')
    extra={int(i):F(t['dual_upper']) for i,t in wt.read('tail_cv/checked.json')['new'].items()}
    extra.update({i:F(base['U'][str(i)]) for i in range(8,13)})
    update=wt.estimate(extra)
    update['mode']={str(k):v for k,v in update['mode'].items()}
    update['history']=base['history']
    # Identical algorithm with the lower 6th and 7th moment prices.
    original=rv.read
    def load(name):
        assert name=='six_defect/lyap_price.json'
        return update
    rv.read=load
    try: cap=rv.run()
    finally: rv.read=original
    price=F(static['abs_upper'])*F(r['stationary_coefficient'][1])
    charge={}
    for j,k in zip('acd',(9,45,18)):
        h=min(F(a['reverse_history']) for a in cap[k]['history'])
        charge[j]=F(r['derivative'][j]['after']['variation'][1])*h
    return dict(gate_D=False,reopen=False,additional_random_inputs=0,
                stationary_abs_upper=display(price),
                drift_abs_upper={j:display(v) for j,v in charge.items()},
                full_six_centered_abs_upper=display(price+sum(charge.values())),
                diagnostic_only_shared_cap_floor=str(int((F('6.20935e-6')-price)/
                    F(r['derivative_total']['variation'][1])*10**8))+'/100000000',
                used_U=update['U'],reverse_bounds=cap)
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=2))
