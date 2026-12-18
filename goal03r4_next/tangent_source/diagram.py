"""Collapse partial cubic Wick diagrams by counts of unmatched legs."""
from functools import lru_cache
from fractions import Fraction as F
from math import factorial,comb
from itertools import combinations_with_replacement
from collections import Counter
@lru_cache(None)
def partitions(d):
    rows=[]
    for width in range(1,d+1):
        kinds=[(j,k) for j in range(1,4) for k in range(1,j+1)]
        for entries in combinations_with_replacement(kinds,width):
            if sum(k for j,k in entries)!=d:continue
            m=Counter(entries)
            take=Counter(j for j,k in entries)
            delta=Counter([j-k for j,k in entries])
            scale=factorial(d)
            for (j,k),r in m.items():scale=scale*comb(j,k)**r//factorial(r)
            rows.append((scale,tuple(take[j] for j in range(1,4)),tuple(delta[j]-take[j] for j in range(1,4)),delta[0]))
    return rows
@lru_cache(None)
def match(s,d):
    for_total=0
    rows=[]
    for factor,take,delta,finish in partitions(d):
        if any(a>b for a,b in zip(take,s)):continue
        for x,n in zip(s,take):factor*=comb(x,n)*factorial(n)
        for_total+=factor
        rows.append((factor*1000**finish,tuple(x+n for x,n in zip(s,delta))))
    assert for_total==factorial(d)*comb(sum(j*x for j,x in enumerate(s,1)),d)
    return rows
@lru_cache(None)
def norm(S):
    if sum(S)==0:return 1
    candidates=[]
    for i,j in enumerate(S):
        if not j:continue
        s=tuple(x-int(k==i) for k,x in enumerate(S))
        v=sum(x*norm(t) for x,t in match(s,i+1))
        candidates.append(v*(1000 if i==2 else 118))
    return min(candidates)
def price(n):
    assert n%2==0
    return F(norm((0,0,n)),1000**n*6**(n//2))
if __name__=='__main__':
    from high import make
    old=make(118)
    for k in range(2,18,2):assert price(k)==old(k)
    for k in range(2,42,2):print(k,float(price(k)*F('.004833')**(k//2)))
