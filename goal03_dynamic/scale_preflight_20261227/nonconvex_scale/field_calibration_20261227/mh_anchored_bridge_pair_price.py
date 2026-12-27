"""All 65536 flag patterns, fixing third values on every held block.
Rational coefficient for the residual of accepted segments only.
No trajectories, no posterior sampling.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from mh_bridge_resolvent_price import cov,mm,trans,eye,inverse,add,trace,nu,upper
@lru_cache(None)
def segment(M,ids):
    if not ids:return F(0),F(0)
    D=[[cov(M,i,j)for j in range(1,M)]for i in ids]
    C=[[cov(M,i,j)for j in ids]for i in ids]
    W=mm(inverse(add(eye(len(ids)),C)),mm(D,trans(D)))
    return trace(W),sum(cov(M,i,i)for i in range(1,M))
worst=(F(0),None);by_accept={};patterns=0
for flags in product((0,1),repeat=16):
    X=[0]
    for f in flags:X.append(X[-1]+f)
    C=sorted({0,X[-1]}|{X[i]for i in range(16)if not flags[i]})
    obs=[X[i]for i in (4,8,12)]
    costs=[]
    for l,r in zip(C[:-1],C[1:]):
        ids=tuple(j-l for j in obs if l<j<r)
        w,_=segment(r-l,ids);costs.append(w)
    # Block diagonal precision, maximum segment trace bounds operator.
    w=max(costs,default=F(0));patterns+=1
    n=X[-1];by_accept[n]=max(by_accept.get(n,F(0)),w)
    if w>worst[0]:worst=w,flags
assert patterns==65536
print('all flags:',patterns,'unique segments:',segment.cache_info().currsize)
print('worst (white):',upper(worst[0]),'physical:',upper(nu*worst[0]), 'flags:',worst[1])
print('bounds by number accepted, physical coordinate:')
for m,w in by_accept.items(): print(m,upper(nu*w))
