"""Recompute all forward drift charges using the dissipative comparison coupling."""
import sys,json
from fractions import Fraction as F
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'pair_force'))
import measure,one,weighted_force as w,cross_new as x
assert not w.base_cost.cache_info().currsize and w.weighted is x.weighted
for r,row in w.load('burn_stein/transfer').items():
    p=int(r)
    w.pure[p][0]=min(w.pure[p][0],F(row['s'])**p)
    for j,a in row['steps'].items():
        i=int(j)
        w.weighted[p][i]=min(w.weighted[p][i],F(a['gradient']))
        w.pure[p][i]=min(w.pure[p][i],F(a['moment']),w.weighted[p][i]/9)
def run():
    w.one=measure.fs.better
    high=w.report()
    M=w.load('burn_stein/burn_prices')['moments']
    measure.high=one.high={str(k):{str(p):x for p,x in row.items()} for k,row in high.items()}
    measure.single=one.single=M
    two=measure.report()
    first=one.report()
    rms={k:x.manual(k,'D') for k in (9,18,45)}
    return dict(high=high,one=first,two=two,rms=rms)
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
