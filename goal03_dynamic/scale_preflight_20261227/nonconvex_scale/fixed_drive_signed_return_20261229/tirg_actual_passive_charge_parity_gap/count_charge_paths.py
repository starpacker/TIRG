"""Certified ordered-path upper count, original R3 passive r=1, integer K=9|k|^2."""
from functools import lru_cache
from itertools import product
R=3
ks=[k for k in product(range(-R,R+1),repeat=3) if sum(x*x for x in k)<=R*R]
rates=[(k,9*sum(x*x for x in k)+1) for k in ks]
@lru_cache(None)
def count(q,p,L):
    if L < 0: return 0
    # constants occur only in trivial even sector; gradient removes this vector
    out=int(q==(0,0,0) and p==1)
    for k,a in rates:
        if a<=L:
            qnew=tuple(i-j for i,j in zip(q,k))
            # too large charge can't be reached with remaining rate; optional exact pruning
            if 9*sum(abs(i) for i in qnew)>L-a and qnew!=(0,0,0): continue
            out+=count(qnew,-p,L-a)
    return out
q=(2,2,0)
for L in [37,38,39,40,41,45,50,55,56,60,65]:
    print(L,count(q,1,L))
assert count(q,1,37)==0
assert count(q,1,38)==1
assert count(q,1,39)==1
