"""Reoptimize signed transfers with conditional orbital prices. No data fitting."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'balance'))
import move as m
from fractions import Fraction as F
def run():
    p=m.load('balance/prices')
    t=m.load('pair_orbit/checked')
    for prev,new in zip(p['pairs'],t['rows'],strict=True):
        for k in ('drift','gradient'):
            assert F(new[k])<=F(prev[k])
            prev[k]=new[k]
    if '--propose' in sys.argv:return m.propose(p)
    u=m.run(p,m.load('pair_balance/params'))
    v=m.load('balance/move')['full']
    for k in ('drift','gradient'):
        estimate=sum(F(b[k])*F(v['variation'][str(i)]) for i,b in enumerate(p['pairs']))
        u['old_move_'+k+'_ub']=m.out(estimate)
    assert F(u['full']['sector_upper'])<F(v['sector_upper'])
    return u
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
