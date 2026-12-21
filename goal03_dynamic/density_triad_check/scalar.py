"""Separate scalar price using the rounded-up combined sixth and seventh norms."""
import sys,json
from pathlib import Path
where=Path(__file__).resolve().parent
sys.path.insert(0,str(where.parent/'density_fenchel'))
import audit as fen
from fractions import Fraction as F
def check():
    ledger=fen.read('density_triad_check/ledger')
    base_read=fen.read
    def prices(key):
        a=base_read(key)
        if key=='density_budget/checked':
            for i in (6,7):a['after_returns']['negative'][i-5]=ledger['costs'][str(i)]
        return a
    # Supply the two new, rounded-up norm bounds to the scalar reserve calculation.
    fen.read=prices
    try:
        result={}
        for name in ('lower','upper'):
            h=ledger[name]
            q=fen.independently([F(x,10**12)for x in h['parameters']])
            assert abs(F(h['objective'])-F(q['objective']))<F(1,10**10)
            result[name]=q
    finally:fen.read=base_read
    return result
if __name__=='__main__':
    out=check()
    print(out)
    path=where/'scalar.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(out,f,indent=1);f.write('\n')
    else:assert out==json.loads(path.read_bytes())
