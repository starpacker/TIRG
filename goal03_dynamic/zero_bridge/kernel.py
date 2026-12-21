"""Project the exact eight-leg remainder onto the scalar zero mode and its transverse force."""
from pathlib import Path
import sys
here0=Path(__file__).resolve().parent
sys.path.insert(0,str(here0.parent/'static_bridge'))
import cert as C
import screen as s
from screen import *
from itertools import combinations
from math import comb
sets={total(A) for n in range(1,4) for A in combinations(legs,n)}
pair=sorted({tuple(sorted((x,neg(x)))) for x in modes if x!=zero})
tri=sorted({tuple(sorted((x,y,neg(total((x,y)))))) for x in modes for y in modes
            if zero not in (x,y,total((x,y))) and neg(total((x,y))) in modes})
assert len(pair)==61 and len(tri)==1116 and len(sets)==10
def choices():
    ans={}
    for j in range(3):ans[(zero,)*j]=(j,())
    for n in range(3):
        for T in pair:
            if n and not set(T)<=sets:continue
            ans[tuple(sorted(T+(zero,)*n))]=(n,T)
    for n in range(4):
        for T in tri:
            r=set(T)
            if not r&sets or (n>=2 and not r<=sets):continue
            ans[tuple(sorted(T+(zero,)*n))]=(n,T)
    return ans

def raw():
    # Reuse the verified fixed point interval propagation in an isolated process.
    s.decimal=C.I
    s.decay=C.exact
    s.rate=C.exactrate
    s.vertex=C.exactvertex
    T=choices()
    o=s.data(T)
    check=json.loads((here/'cert.json').read_bytes())
    def ends(v):return [end(F(v.a,C.SCALE),False,30),end(F(v.b,C.SCALE),True,30)]
    for j,name in enumerate(('constant','Y','pair000')):
        a,b=map(F,ends(o[j,()]))
        x,y=map(F,check[name])
        assert a<=y and x<=b
    one=Counter()
    for (n,V),x in o.items():
        if not V:continue
        if len(V)==2:
            z=9*g*dot(V[0],V[0])-beta/2
            one[n]+=x*(2*z*cov(V))
            one[n+1]+=x*(-cov(V))
            if n:one[n-1]+=x*(-n/m*cov(V))
        else:one[n]+=x*(-cov(V))
    var=[F() for _ in range(3)]
    for V in pair:
        a=9*g*dot(V[0],V[0])-beta/2
        for i,z in enumerate((4*a*a,-4*a,1)):var[i]+=z*cov(V)
    var[0]+=sum(cov(V)/mult(V) for V in tri)
    low=var[0]-var[1]**2/(4*var[2])
    assert min(var[2],low)>0
    assert set(one)<=set(range(4))
    return dict(targets=len(T),conditional_wick=[ends(o[j,()]) for j in range(3)],
                cross_wick=[ends(one[j]) for j in range(4)],variance_power=list(map(str,var)),
                variance_min_ge=end(low),drift_power=list(map(str,[bias+beta/(2*m),lin-m+1/(2*m),-beta/2,F(-1,6)])))
if __name__=='__main__':print(json.dumps(raw(),indent=1))
