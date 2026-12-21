"""Reprice the physical polynomial in the damped hidden control."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'vis_flow'))
import visible as v
from fractions import Fraction as F
import json
assert __debug__
def run():
    a=F('.5127')
    assert 2396-3125*a>0 and (2396-3125*a)**2>6*324**2
    lam,y,t=F(156),F(1,2),F(17,2)
    def weight(k):
        q=1+a*k
        return 1+y*(1-y)*(1-v.f.get(k,0))*(t-2*q)/(q+lam*(1-y))
    return dict(gradient=str(a),damping=str(lam),y=str(y),young=str(t),
                certificate=v.one({k:weight(k) for k in set(v.K)}))
if __name__=='__main__':print(json.dumps(run(),indent=1))
