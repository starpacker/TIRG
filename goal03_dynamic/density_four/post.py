"""Apply certified band endpoints to the full joint source once."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt,ceil
import json
folder=Path(__file__).resolve().parent
unit=10**22
def up(x):return fixed(ceil(x*unit))
def down(x):return fixed(x*unit//1)
def fixed(n):
    x,y=divmod(abs(n),unit)
    return ('-' if n<0 else '')+str(x)+'.'+str(y).zfill(22)
def sqrt(x):
    b=F(1+isqrt(ceil(x*unit**2)-1),unit)
    assert b*b>=x
    return b
def run():
    j=json.loads((folder/'joint.json').read_bytes())
    bands=json.loads((folder.parent/'density_high'/'summary.json').read_bytes())['bands']
    a,b=map(F,j['center'])
    out={}
    for key,d in bands.items():
        P=F(j['sobolev'])*sqrt(F(d['energy']))
        Q=F(j['rms'])*F(d['sigma'])
        debit=min(P,Q)
        rows={}
        for tag,row in d['rows'].items():
            delta=F(row['before'])
            rows[tag]=dict(before=row['before'],after=down(delta+a-debit))
        out[key]=dict(energy=d['energy'],sigma=d['sigma'],fee_gradient=up(P),fee_density=up(Q),
                      interval=[down(a-debit),up(b+debit)],rows=rows)
    return dict(unit='1e-6',joint_nonzero=j['nonzero'],full_nonconstant_paid=12+j['nonzero'],
                bands=out,other_terms_unpriced=True,complete_sign=None)
if __name__=='__main__':print(json.dumps(run(),indent=1))
