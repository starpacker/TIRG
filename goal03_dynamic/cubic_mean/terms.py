"""Exactly project every Wick monomial of uniform-mode degree at least three."""
from pathlib import Path
import sys
cubic_directory=Path(__file__).resolve().parent
sys.path.insert(0,str(cubic_directory.parent/'static_bridge'))
import cert as C
import screen as s
from stein import *
from itertools import combinations
def generated():
    out={}
    def add(v):
        T=tuple(sorted(tuple(v)+(zero,)*3))
        out[T]=canon(T)
    add(legs)
    add(legs+(zero,))
    for i,j in combinations(range(4),2):
        x=total((legs[i],legs[j]))
        add((x,)+tuple(u for k,u in enumerate(legs) if k not in (i,j)))
    for i,x in enumerate(legs):
        for a in order:
            b=minus(x,a)
            if zero not in (a,b) and b in q:
                add((a,b)+tuple(u for k,u in enumerate(legs) if k!=i))
    return out
def run():
    s.decimal=C.I
    s.decay=C.exact
    s.rate=C.exactrate
    s.vertex=C.exactvertex
    T=generated()
    A=s.data(T)
    orig=json.loads((cubic_directory.parent/'static_bridge/cert.json').read_bytes())
    names={canon(k):v for k,v in target().items()}
    rows=[]
    v=F()
    for label,t in sorted(A.items()):
        low=F(t.a,C.SCALE)
        high=F(t.b,C.SCALE)
        assert high-low<F('1e-31')
        name=names.get(label)
        if name:
            a,b=map(F,orig[name])
            assert name in ('H3','H4') and max(low,a)<=min(high,b)
        else:v+=max(low**2,high**2)*var(label)
        rows.append([name,label,end(low,False,30),end(high,True,30)])
    assert set(T.values())==set(A)
    assert set(k[0] for k in rows)=={'H3','H4',None}
    return dict(targets=len(T),orbits=len(A),extra_variance_upper=end(v,True,32),rows=rows)
if __name__=='__main__':print(json.dumps(run(),separators=(',',':')))
