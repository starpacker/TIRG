"""Rebuild the thermal prices and apply the static B correction once."""
from quantitative import prepare,calculate,root,F
from thermal import collect
from correlated import correction
from pathlib import Path
import sys,json
def discount(o):
    sys.path.insert(0,str(root/'weakdual/thermal'))
    import profile_discount
    assert Path(profile_discount.__file__).resolve()==root/'weakdual/thermal/profile_discount.py'
    prices=profile_discount.adjustments(o)
    for k in ('','basic_'):
        assert (o[k+'unadjusted_joint']+o['delta'])/(1-o['shrink'])==o[k+'joint']
        assert k+'thermal' not in o
        o[k+'thermal']=prices[k]
        o[k+'joint']=o[k+'unadjusted_joint']+prices[k]
    correction(o,dict(delta=o['delta'],shrink=o['shrink']))
    return o
def full():
    d=prepare(collect())
    discount(d['orbit'])
    return calculate(d)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==1
    print(json.dumps(full(),default=str))
