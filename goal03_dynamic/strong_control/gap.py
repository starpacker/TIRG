"""Price the change from the actual full rate, with no upper bound on its baseline."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'vis_flow'))
import visible as v
assert __debug__
def run():
    a=F('.5127')
    lam,t=F(120),F(9)
    def weight(k):
        q=1+a*k
        return (1-v.f.get(k,0))*(t-2*q)/(2*q+lam)
    return dict(gradient=str(a),damping=str(lam),young=str(t),
                certificate=v.one({k:weight(k) for k in set(v.K)}))
if __name__=='__main__':print(json.dumps(run(),indent=1))
