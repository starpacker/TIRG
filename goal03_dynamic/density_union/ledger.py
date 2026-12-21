"""Only include the sectors proved in the joint stationary bound."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'density_peak'))
from account import *
from math import isqrt
def root(q):return F(isqrt((10**54*q)//1)+1,10**27)
def result(extra=False,boost=False):
    c=read('density_union/form')['cases']['A9T']
    if boost:c=read('density_adjoint_boost/checked')
    E=F(read('density_adjoint4/bound')['tail_energy'])
    if extra:
        E=F(read('density_extra_freq/checked')['constant_low_Qg_Q1']['tail_energy'])
    low=F(read('density_signed/ledger')['signed']['lower_charge'])
    md=read('density_signed_check/bound18')['bounds']
    omitted=root(E*sum(F(md[m]['tail_norm'])**2 for m in ('9','10')))
    dynamic=F(read('density_current_delta/account2')['history'])
    amp=F(read('density_reprice/checked')['amplitude_error'])
    left,right=map(F,read('density_cycle/lower')['combined_center'])
    shift=low+omitted+amp+dynamic
    a=left+F(c['interval'][0])-shift
    b=right+F(c['interval'][1])+shift
    return dict(unit='1e-6 F',degrees_to_8=hi(low),omitted=hi(omitted),grid=hi(amp),marked=hi(dynamic),
        increment=[lo(a),hi(b)],partial={k:lo(z+a)for k,z in baseline().items()},
        unpriced='histories with fewer than five ordinary uniform slots',
        complete_sign=None,gate_D=False,reopen=False,new_trajectories=0,confirmation=False)
if __name__=='__main__':print(json.dumps(dict(base=result(),stronger=result(True),boost=result(True,True)),indent=1))
