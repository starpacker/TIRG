"""Apply the displacement estimates on the same physical marginal.
The two independent cost implementations read the same guide norm bounds.
"""
import sys,json,importlib.util
from pathlib import Path
from fractions import Fraction as F
import cost,control
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('audit',here.parent/'feedback_cost_review/verify.py')
audit=importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)

def setup():
    new=cost.read('feedback_op/cost.json')['cost']
    for p in (4,6):
        u=F(new[str(p)]['upper'])
        assert u<=audit.u[p] and u<=F(cost.flow[str(p)]['upper'])
        audit.u[p]=u
    cost.flow=new
    cost.cost_terms.cache_clear()

def run(params):
    tab={}
    for s in 'AB':
        audit.coeff[s]=params[s]
        audit.ctrl[s]=control.proof(s,params[s])
        audit.fbase['prices'][s]={k:cost.show(v) for k,v in cost.cost_terms(s).items()}
        own,_,p,r=audit.audit_coeff(s)
        exact=audit.chord(s,own)
        assert F(exact['upper'])<F(cost.read('feedback_cost_review/checked.json')[s]['direct']['upper'])
        tab[s]=dict(p=p,r=r,rates={k:audit.text(v) for k,v in own.items()},
                    rectangle=audit.ctrl[s],chord=exact)
    return tab
if __name__=='__main__':
    assert __debug__
    setup()
    if '--propose' in sys.argv:
        print(json.dumps({s:control.suggest(s,m=100) for s in 'AB'},indent=2))
    else:
        print(json.dumps(run(cost.read('feedback/trial2.json')),indent=2))
