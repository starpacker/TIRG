"""Upper bounds on P_pi(D>z) and E_pi(D-z)_+, D=64A. No law of proposals sampled."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from math import isqrt,ceil
import sys
here=Path(__file__).resolve().parent
unit=10**60
first=20
last=300
@lru_cache(None)
def read():
    d={}
    for row in (here/'force.tsv').read_text(encoding='ascii').splitlines()[1:]:
        k,p,e=map(int,row.split())
        d[k]=(F(p,unit),F(e,unit))
    assert sorted(d)==list(range(first,last+1))
    for j in range(2):
        assert all(d[k][j]>=d[k+1][j]>0 for k in range(first,last))
    return d
def cell(x):
    # Floor the exact input before capping. Pass decimal strings or Fractions for exact hundredths.
    k=min(last,int(F(x)*100//1))
    if k<first:raise ValueError('available for D >= .20')
    return read()[k]
def probability(x):return cell(x)[0]
def excess(x):return cell(x)[1]
def clock(x):
    """Passive average of D, including L over any number n of steps after 64/n scaling."""
    x=F(x)
    return min([F(1)]+[e/(x-F(k,100)) for k,(p,e) in read().items() if x>F(k,100)])
def line(k):
    return str(k)+'\t'+'\t'.join(str(int(x*unit)) for x in cell(F(k,100)))
if __name__=='__main__':
    for k in range(20,101,5):
        x=F(k,100)
        print('hundredths D, P, excess, P_average',k,*map(float,(*cell(x),clock(x))))
