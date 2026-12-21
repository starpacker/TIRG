"""Reverse two insertions against all invariant cubic Wick coordinates."""
from pathlib import Path
from math import isqrt,ceil
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'static_bridge'))
import screen as s
import cert as c
from stein import *
assert __debug__
def install():
    s.decimal=c.I
    s.decay=c.exact
    s.rate=c.exactrate
    s.vertex=c.exactvertex
def make_targets():
    t=fresh(zero,3)
    t=[k for k in t if k.count(zero)<=2]
    return {k:canon(k) for k in t}
def root(x):
    return F(1+isqrt(ceil(x*10**48)-1),10**24) if x else F()
def summarize(p,a):
    old={canon(k):label for k,label in target().items()}
    ref=json.loads((here/'cert.json').read_bytes())
    rows=[]
    by=defaultdict(Counter)
    for H in sorted(set(p.values())):
        if H in a:
            b=a[H]
            l=F(b.a,c.SCALE)
            r=F(b.b,c.SCALE)
            assert r-l<F('1e-31')
        else:l=r=F(0)
        lo=end(l,False,31);hi=end(r,True,31)
        u=max(abs(F(lo)),abs(F(hi)))*10**6
        name=old.get(H)
        if name:
            x,y=map(F,ref[name]);assert x<=r and y>=l
        raw=u*u*var(H)
        z=H.count(zero)
        by[z]['count']+=1
        if not name:
            by[z]['unpriced']+=1
            by[z]['nonzero']+=int(l*r>0)
            by[z]['variance']+=raw
            by[z]['sobolev2']+=raw/rate(H)
        rows.append([name,H,lo,hi])
    def table(k):
        return dict(count=k['count'],remaining=k['unpriced'],nonzero_certified=k['nonzero'],
           norm=end(root(k['variance']),True,20),sobolev=end(root(k['sobolev2']),True,20))
    total=Counter()
    for k in by.values():total.update(k)
    return dict(raw_unit='physical',norm_unit='1e-6',targets=len(p),by_zero={i:table(v) for i,v in by.items()},total=table(total),rows=rows)
def run():
    install()
    p=make_targets()
    d=s.data(p)
    assert set(d)<=set(p.values())
    return summarize(p,d)
if __name__=='__main__':print(json.dumps(run(),separators=(',',':')))
