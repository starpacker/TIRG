"""Deterministic algebra test with direct position-wise force insertions."""
from project8 import *
from collections import Counter
from itertools import combinations
from functools import cache
from fractions import Fraction as F
from io import BytesIO
def fixture():
    # Include every closed triple, plus full repeated, complementary,
    # disjoint and overlapping quartets. Exact integer tests only.
    words=set()
    for v,_ in q.replacement(0,3):
        for group in ((61,)*5,(61,0,122,1,121),(61,13,109,50,72)):
            words.add(q.canon(v+bytes(group)))
    for k in range(62):
        a=bytes([k,122-k])
        b=bytes([61-k,61+k])
        c=bytes([0,122,7,115])
        for H in (a*4,a*3+b,a+b+c,a*2+b*2):words.add(q.canon(H))
    # Genuinely closed quadruples without opposite pairs.
    for k in (2,19,61,80):
        A=q.replacement(-q.w[k],3)
        for v,_ in A[::57]:
            H=bytes([k])+v
            words.add(q.canon(H*2))
    for n,H in enumerate(sorted(words)):
        x=(2**89-1-n**5) * (-1)**n
        if n==11:x=0
        yield H,x
@cache
def direct(A):
    a=0
    for j in range(len(A)):
        v=q.vertex(A[j],tuple(A[:j]+A[j+1:]),0)
        assert len(v)==1 and v[0][0]==b''
        a+=v[0][1]
    return a
def test():
    inputs=dict(fixture())
    payload=b''.join(k+x.to_bytes(16,'little',signed=True) for k,x in inputs.items())
    out,src=native(BytesIO(payload),chunk=23)
    exact=Counter()
    paths=[0,0]
    for H,x in inputs.items():
        assert q.mom(H)==q.zero and q.canon(H)==H
        for d in (3,4):
            for I in combinations(range(8),d):
                A=bytes(H[i]for i in I)
                if sum(q.w[i]for i in A):continue
                J=q.canon(q.without(H,I))
                exact[J]+=F(500*10**10*x*direct(A),q.B*q.rate(H))
                paths[d-3]+=1
    assert paths==src['paths'] and out.keys()==exact.keys()
    for J,(a,b)in out.items():assert a<=exact[J]<=b
    return dict(scope='deterministic algebra only',source=src,outputs=len(exact),
          max_width=max(b-a for a,b in out.values()))
if __name__=='__main__':record('test',test())
