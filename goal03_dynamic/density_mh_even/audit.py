"""Rebuild all clock moment coefficients by ordered edges, without exponential series."""
from collections import Counter
from itertools import combinations
from functools import lru_cache
from clock import root,here,upper,moment,last,unit,F,fac,comb,ceil,old,json
from pathlib import Path
import sys
@lru_cache(None)
def transition(s):
    a=Counter()
    for i,j in combinations(range(len(s)),2):
        v=list(s)
        v[i]=abs(v[i]-1)
        v[j]=abs(v[j]-1)
        a[tuple(sorted(v))]+=1
    return a
def bygraphs(K,p):
    end=p*(0,)
    total=[F(0)]*(last+1)
    for i,c in enumerate(upper[p]):
        initial=(K,)*(2*i)+(K+1,)*(p-2*i)
        current=Counter({initial:1})
        for t in range(last+1):
            assert sum(current.values())==comb(p,2)**t
            total[t]+=c*comb(p,2*i)*current[end]/fac(t)
            if t==last:break
            nxt=Counter()
            for s,n in current.items():
                for y,m in transition(s).items():nxt[y]+=n*m
            current=nxt
    assert [ceil(v*unit)for v in total]==moment(K,p)[:-1]
    return sum(v!=0 for v in total)
def check():
    # Compare exact display endpoints of the old moment receipts.
    path=root/'goal03r4_next'
    for s,y in zip((path/'tangent_source/power.txt').read_text().splitlines()[1:10],
                   sum(upper.values(),[]),strict=True):
        assert F(s.split(', ')[-1].rstrip(']'))<y
    import verify as v
    grid=list(zip(*(map(int,s.split()) for s in (path/'memory_response/prices.tsv').read_text().splitlines())))
    assert v.price('odd',grid[1])<v.R(old.numerator)/old.denominator
    for K in (2,4,6):
        print(K,[bygraphs(K,p)for p in upper])
    data=json.loads((here/'checked.json').read_bytes())
    # Check affordability after outward display rounding, using exp(t) below 1/(1-t).
    t=F('.094')
    exp=sum(t**i/fac(i)for i in range(11))+t**11/fac(11)/(1-t/12)
    for v in data['pairs'].values():
        x=F(v['joint'])+F(v['remaining'])
        assert 2*exp*(x-F('1e-13'))**2+F('.00004552300')<F('.002343757453728')
if __name__=='__main__':
    assert __debug__
    check()
