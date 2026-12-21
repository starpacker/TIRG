"""Absolute input transfer for column reconstruction, sparse folds and frequency quadrature."""
from pathlib import Path
import sys
rootp=Path(__file__).resolve().parent
sys.path.insert(0,str(rootp.parent/'density_time_guard'))
import rational as r
import json
from fractions import Fraction as F
from collections import defaultdict,Counter
def table(k):return json.loads((rootp/(k+'.json')).read_bytes(),parse_float=F)
def transfer():
    g=table('../density_time_guard/mass')
    mass={t:{n:F('1.000001')*sum(v[n]for v in vec) for n in range(1,8)}for t,vec in g.items()}
    data=table('columns')
    bill=defaultdict(lambda:defaultdict(Counter))
    for name,x in data.items():
        E,A=name.split('_')
        # A common orbit of the pre-D3 output lies in exactly one hash part.
        assert x['terms']<=9 and x['scale']<650 and x['columns']<=5000
        for mask,T in x['values'].items():
            u=r.apply(mass[E],True)
            if E!=A:
                assert E[:-1]==A and E[-1]=='c'
                u={k:v*r.mult(n,r.f.root[1])[k]for n,v in u.items()if v and (k:=n+2*int(mask)-1)>0}
            for m in range(1,9):
                if not u.get(m):continue
                for t,(res,prod,inp)in zip(x['labels'],T[str(m)],strict=True):
                    charges=dict(reconstruction=res,scalar=F('1e-9'),inner=F('2e-12')*(prod+inp),
                                 fold=prod*(F('6e-9')if m<6 else F('5e-8')if m==6 else F('1e-11')))
                    for col,amt in charges.items():
                        bill[col][t][m]+=amt*u[m]
    result={}
    for col,labels in bill.items():
        result[col]=r.charge({t:r.apply(v,True)for t,v in labels.items()})
    return dict(rows=result,total=r.dec(sum(F(v['total'])for v in result.values())))
if __name__=='__main__':print(json.dumps(transfer(),indent=1))
