"""Wick degree six of the one-form. All selected components are tested modulo gradients."""
import json,gzip,math
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr
from math import factorial,prod
from pressure import S,canonical
from pivot import here,rot,fmt,q,ball
import support
import static_price as s
from functools import lru_cache

@lru_cache(None)
def split(l,u,need):
    if need>l:return []
    out=[]
    for tail in cwr(range(123),l-need-1):
        k=tuple(a-sum(ball[i][j] for i in tail) for j,a in enumerate(ball[u]))
        if k not in s.idof:continue
        i=s.idof[k]
        if tail and i<tail[-1]:continue
        w=tuple(sorted(tail+(i,)+(61,)*need))
        if l==3:
            r=F(-1,prod(factorial(h) for h in Counter(w).values()))
        else:
            d=sum(m*n for m,n in zip(ball[w[0]],ball[w[1]]))
            r=(-F(9,50)*d-F('.412'))*(2 if w[0]!=w[1] else 1)
        out.append((w,r))
    return out

def raw_terms(data,minzero):
    raw=defaultdict(lambda:defaultdict(lambda:[0,0]))
    for w,i,j,r,M,c in data:
        if len(w) not in (4,5):continue
        x,y=map(F,c)
        for t,a,b in ((r,i,j),(i,j,r),(j,r,i)):
            for u,v,sign in ((a,b,1),(b,a,-1)):
                base=M+[t,v]
                need=max(0,minzero-base.count(61))
                order=7-len(base)
                assert order in (2,3) and u!=61
                if need>=order:continue
                if not minzero and 61 in base:continue
                nlow=sum(s.K[i]<=18 for i in base)
                for word,alpha in split(order,u,need):
                    if not minzero and (61 in word or nlow+sum(s.K[i]<=18 for i in word)<3):
                        continue
                    z=tuple(sorted(base+list(word)))
                    d=raw[z][v]
                    h=sign*q[t]*S*alpha
                    d[0]+=int(min(x*h,y*h)//1)
                    d[1]+=math.ceil(max(x*h,y*h))
    return raw

def check(data,zero):
    raw=raw_terms(data,zero)
    coeff=defaultdict(lambda:defaultdict(lambda:[0,0]))
    for w,entry in raw.items():
        rep,g=canonical(w)
        for v,(lo,hi) in entry.items():
            for A in g:
                d=coeff[rep][A[v]]
                d[0]+=lo
                d[1]+=hi
    out=Counter()
    iso=Counter()
    for w,by in coeff.items():
        m=Counter(w)
        assert len(w)==7 and m[61]>=zero
        n=48//len(canonical(w)[1])
        common=F(n*prod(factorial(t) for t in m.values()),(48*S)**2)/prod(q[k] for k in w)
        var=F()
        for u in m:
            for v in m:
                if v>=u:continue
                lo=m[u]*by[v][0]-m[v]*by[u][1]
                hi=m[u]*by[v][1]-m[v]*by[u][0]
                var+=q[u]*q[v]*max(0,lo,-hi)**2/(m[u]*m[v])
        value=(common*var*10**44/sum(q[k] for k in w))//1
        out[m[61]]+=value
        if not support.reach(w):iso[m[61]]+=value
    def low(z):return fmt(F(math.isqrt(z),10**22))
    return dict(degree=7,zero_min=zero,orbits=len(coeff),
                gamma_only=True,projected_L2_lower=low(sum(out.values())),
                outside_two_insertions_L2_lower=low(sum(iso.values())))
if __name__=='__main__':
    import sys
    data=json.loads(gzip.decompress((here/'pivots.json.gz').read_bytes()))
    data.extend(json.loads((here/'extra.json').read_bytes()))
    print(json.dumps(check(data,int('--low' not in sys.argv)),indent=2))
