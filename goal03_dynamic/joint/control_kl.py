"""Joint stationary camera estimate from signed shell combinations."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
for name in ('feedback','vis_flow'):
    sys.path.insert(0,str(here.parent/name))
import limits as l
import refined as r
from functools import cache

def setup():
    r.setup()
    # Direct check of the separate envelope with a different parameterization.
    audit=r.audit
    assert l.V==audit.N2 and l.tau==audit.T
    assert all(v['weights']=={str(k):str(f*(f-2*F(g))) for k,f in audit.f.items()}
               for g,v in l.data['cross'].items())
    @cache
    def direct(y):
        vis=y is None
        if vis:y=F(1)
        base=(1-y)**2*l.V+y*(2-y)*l.hi
        a=F(1,3) if vis else 2*y-1
        seq=[]
        for g in set(l.caps)|{F(i,100) for i in range(34)}:
            # For signed linear functions any two bracketing knots suffice.
            C=min(((b-g)*u+(g-d)*v)/(b-d)
                  for d,u in l.caps.items() for b,v in l.caps.items() if d<=g<=b and d<b)
            c=a-2*y*g
            b=y*audit.root(g*g*l.V+C)
            seq.append(base+max(c*t*t+2*b*t for t in
                      ([0,l.tau]+([-b/c] if c<0 and -b/c<l.tau else []))))
        assert min(seq)<=l.envelope(y,vis)[0]
        return min(seq)
    audit.price=direct
    for obj in (r.cost,r.control):
        obj.visible=lambda:l.envelope(F(1),True)[0]
        obj.loss=lambda y:l.envelope(y)[0]
def run(params):
    tab=r.run(params)
    for s,a in tab.items():
        assert F(a['chord']['upper'])<F(r.cost.read('feedback/refined.json')[s]['chord']['upper'])
    return tab
if __name__=='__main__':
    assert __debug__
    setup()
    if '--propose' in sys.argv:
        print(json.dumps({s:r.control.suggest(s,m=100) for s in 'AB'},indent=2))
    else:print(json.dumps(run(r.cost.read('joint/params.json')),indent=2))
