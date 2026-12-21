"""Deterministic position-by-position verification at both integer scales."""
from transfer import *
from collections import Counter
from itertools import combinations
from functools import cache
from fractions import Fraction as F
from io import BytesIO
sys.path.insert(0,str(here.parent/'density_eight_low'))
from test8 import fixture
@cache
def direct(A):
    g=0
    for j in range(len(A)):
        a=q.vertex(A[j],tuple(A[:j]+A[j+1:]),len(A)-2)
        assert len(a)==1
        B,p=a[0]
        g+=p
    return B,g
def test():
    inputs=dict(fixture())
    payload=b''.join(k+x.to_bytes(16,'little',signed=True) for k,x in inputs.items())
    exact=Counter()
    paths=[0,0]
    for H,x in inputs.items():
        assert q.mom(H)==q.zero and q.canon(H)==H
        for d in (2,3):
            for I in combinations(range(8),d):
                A=bytes(H[i]for i in I)
                p=sum(q.w[i]for i in A)
                if (d==2 and p)or (d==3 and p not in q.ix):continue
                B,g=direct(A)
                J=q.canon(q.without(H,I)+B)
                exact[J]+=F(500*x*g,q.B*q.rate(H))
                paths[d-2]+=1
    out,src=native(BytesIO(payload),chunk=23,exact=exact)
    assert paths==src['paths'] and out.keys()==exact.keys()
    assert src['raw_labels']==sum(q.orbit(H)for H in exact)
    buf=pack(out)
    for H,x,e,n in middle.fmt.iter_unpack(buf):
        assert abs(int.from_bytes(x,'little',signed=True)-exact[H])<=e
    return dict(scope='deterministic algebra only',source=src,outputs=len(exact),
          sha256=hashlib.sha256(buf).hexdigest(),max_radius=max(e for z,e,n in out.values()))
if __name__=='__main__':record('test',test())
