"""Eliminate repeated uniform-mode powers in the exact Wick generator."""
from pathlib import Path
import sys,struct,time,zlib
path=Path(__file__).resolve().parent
sys.path.insert(0,str(path.parent/'spectral_gap'))
from modes import *
assert __debug__
z0=bytes([Z])
def bare(u):return u.replace(z0,b'')
def build(u):
    """For uniform degree l, multiply term (e,j) by (l if e else 1)*binom(l-e,j)."""
    assert not u.count(Z)
    tabs=defaultdict(Counter)
    for a,an in list(Counter(u).items())+[(Z,1)]:
        e=int(a==Z)
        r=u.replace(bytes([a]),b'',1)
        for b in range(4):
            for c,mm in Counter(bytes(r[i] for i in pos) for pos in combinations(range(len(r)),b)).items():
                left=r
                for v in c:left=left.replace(bytes([v]),b'',1)
                for j0 in range(4-b):
                    for k in range(4-j0-b):
                        for s,y in vertex(a,c+z0*j0,k):
                            if y:
                                v=canon(left+bare(s))
                                tabs[v,s.count(Z)-e-j0][e,j0]+=y*an*mm
    tabs[u,0][0,0]-=rate(u)*(B//500)
    tabs[u,0][1,0]-=q[Z]*(B//500)
    return {m:tuple((e,j0,x) for (e,j0),x in a.items() if x) for m,a in tabs.items() if any(a.values())}
def evaluate(a,l):
    return sum(x*(l if e else 1)*comb(l-e,j0) for e,j0,x in a if l>=e+j0)
def ready(R):
    d=defaultdict(list)
    cols=states(R)
    for i,h in enumerate(cols):
        assert canon(h)==h and mom(h)==zero and 0<rate(h)<R*500
        d[bare(h)].append((h.count(Z),i))
    return cols,d
def unpack(u,l):
    return bytes(sorted(u+z0*l))
def compare(u,l,tabs):
    x={unpack(v,l+b):evaluate(a,l) for (v,b),a in tabs.items() if evaluate(a,l)}
    y=column(unpack(u,l))
    assert x=={k:v for k,v in y.items() if v}
    return len(x)
def test(R=133):
    cols,d=ready(R)
    sel=sorted(d,key=lambda u:(len(u),u))
    support=Counter()
    for h in (sel[:1]+sel[-1:]+sel[1::max(1,len(sel)//9)]):
        t=build(h)
        for l in sorted({i for i,j0 in d[h]}&{0,1,2,3,4,d[h][-1][0]}):
            support[len(h),l]+=compare(h,l,t)
    return dict(basis=len(cols),bare=len(d),cases=len(support),nonzero=sum(support.values()))
if __name__=='__main__':print(json.dumps(test(),indent=1))
