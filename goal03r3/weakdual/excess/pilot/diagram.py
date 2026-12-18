from functools import lru_cache
from math import prod,comb,factorial
from itertools import product
from collections import Counter
@lru_cache(None)
def branches(state,d):
    counters=Counter(state)
    def explore(a,n,remain,prefix,take):
        if a==5:
            if remain==0:yield tuple(prefix),take
            return
        if n==0:
            yield from explore(a+1,counters.get(a+1,0),remain,prefix,take)
            return
        if remain==0:
            yield tuple(prefix+[a]*n+[k for k in range(a+1,5) for _ in range(counters[k])]),take
            return
        for j in range(min(a,remain)+1):
            yield from explore(a,n-1,remain-j,prefix+([a-j] if a>j else []),take*comb(a,j))
    total=Counter()
    for x,k in explore(1,counters[1],d,[],factorial(d)):
        total[tuple(sorted(x))]+=k
    return list(total.items())

def solve(n=12):
    ratios=(1,.277,.128,.277,1)
    @lru_cache(None)
    def f(state):
        if not state:return 1.
        def choose(d):
            rem=list(state);rem.remove(d)
            return ratios[d]*sum(c*f(x) for x,c in branches(tuple(rem),d))
        return min(choose(d) for d in set(state))
    for i in range(2,n+1,2):
        val=(f((4,)*i)/24**(i//2))**(1/i)
        print(i,val,val*.004892)
if __name__=='__main__':solve(16)
