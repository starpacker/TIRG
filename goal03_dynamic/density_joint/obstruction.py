"""Exact data for the K=72 single-shell obstruction to a joint local bound."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
K=72
S={w for w in product(range(-3,4),repeat=3) if 9*sum(i*i for i in w)==K}
pairs=Counter(tuple(x+y for x,y in zip(i,j))for i,j in product(S,repeat=2))
n,t,u=len(S),sum(pairs[i] for i in S),sum(v*v for v in pairs.values())
assert (n,t,u)==(12,48,540)
C0=F(K*t*t,4*n)/(F(u,3)-F(t*t,4*n))
assert C0==F(288,11)
def lower(e,h,w=F()):
    assert type(e) is F and e>0
    return max(81*h*h/e,C0*(1+(1-w)**2/e))
if __name__=='__main__':
    for e in [F(1,20),F(1,4)]:
        for h in [F(1,2),F(1)]:print(e,h,lower(e,h))
