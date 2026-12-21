"""Combine the retained mean Gram supports and the two-direction Hessian."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'transverse_tilt'))
import check as x
assert __debug__ and x.here==here.parent/'transverse_tilt'
def run():
    d=x.c.read('free_mean/checked.json')
    old=x.c.read('transverse_tilt/checked.json')
    for k,t in old.items():
        p=int(k)
        y=min(F(row[4]) for row in d[k]['rows'])
        s=min(F(row[3]) for row in d[k]['rows'])
        t['s']=x.text(min(F(t['s']),x.rt(s,p)))
        j=t['steps']['1']
        j['gradient']=x.text(min(F(j['gradient']),y))
        j['moment']=x.text(min(F(j['moment']),y/9))
        x.prices[p]=F(j['moment'])
    x.mixed=old
    return x.run()
if __name__=='__main__':print(json.dumps(run(),indent=1))
