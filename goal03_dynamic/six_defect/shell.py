"""Physical second moments of the Gaussian-solenoidal flow on the visible mode shells."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'hodge'))
import flow as h
def one(k):
    w=[F(i==k) for i in h.K]
    n=sum(w)
    rows,_,d=h.make(w)
    a,b=h.charge(rows)
    upper=d+a[1]+sum(F(v[0]) for v in b.values())
    return dict(n=int(n),gauss=h.fmt(d,-1),first=h.fmt(a[1],-1),higher=b,upper=h.fmt(upper,-1))
if __name__=='__main__':
    print(json.dumps({k:one(k) for k in (9,18,45)},indent=2))
