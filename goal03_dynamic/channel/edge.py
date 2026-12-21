"""Refine the original observable B second moment by common angular displacement prices."""
from pathlib import Path
import sys,json
from functools import lru_cache
from fractions import Fraction as F
import orbit as o
from goal03_dynamic.edge2 import check as e
from goal03_dynamic.edge2.check import K,n,rt,trim,out
base=e.budget_r
@lru_cache(None)
def angular(terms,r):
    if r==2:
        return base(terms,r)
    if r%2:
        return trim(rt(angular(terms,r-1)*angular(terms,r+1)))
    assert 4<=r<=14
    prices=[base(terms,r)]
    for a,t in o.moments.items():
        u=sum(x*x*rt(F(2,n[i])**2/(K[i]+a if a else F(1))**2,r) for i,x in terms)
        prices.append(trim(o.interpolate(t,F(r))*(u/2)**(r//2)))
    return min(prices)
def main():
    assert __debug__
    new=o.load('channel/rescale.json')
    assert F(new['full']['combined']['upper'])<F('1.171432')
    e.H.update({2:F('1.171432'),4:F(1871),6:F(10227069)})
    e.H4=F(3912)
    e.budget_r=angular
    # base for 4 uses only the endpoint 2 and 6 via e.budget_r.
    return e.run()
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
