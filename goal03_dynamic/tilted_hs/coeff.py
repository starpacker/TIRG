"""Conditional Wick kernels and the diagonal action in the centered square-root bound."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial,prod
from collections import defaultdict,Counter
from importlib.util import spec_from_file_location,module_from_spec
import json
here=Path(__file__).resolve().parent
spec=spec_from_file_location("noise_audit",here.parent/'stein_noise_review/verify.py')
v=module_from_spec(spec)
spec.loader.exec_module(v)
assert __debug__
def vec(a,b):
    # M_aa as a linear function of :G_b G_-b:
    i,j=v.k[a],v.k[b]
    return v.quad(i,i,j,j,v.K(v.add(v.S[a],v.S[b])),v.K(v.add(v.S[a],v.S[v.inv[b]])),True)

def run():
    raw,count,limit=v.plain()
    wick=v.heat(raw)
    tab=json.loads((here.parent/'stein/noise.json').read_bytes())
    assert v.norms(wick)==list(map(F,tab['squared'])) and count==tab['size']
    # Squared HS norm, Wick ordered in the perpendicular field only.
    H=[[1],[0,1],[-1,0,1],[0,-3,0,1],[3,0,-6,0,1]]
    poly=defaultdict(lambda:[0]*5)
    for key,w in wick.items():
        u=tuple(k for k in key if k!=v.z)
        for j,t in enumerate(H[len(key)-len(u)]):poly[u][j]+=t*w
    # Diagonal centers in the rounded matrix, normalized by 1/scale.
    piv=[]
    for i,k in enumerate(v.k):
        b=vec(i,v.z)
        a=v.trunc(-v.e1/v.rate[i])-b
        f=v.trunc(v.lin(k,k,0),v.m)
        piv.append((a,f,b))
        for d,x in enumerate(piv[-1]):
            for j,y in enumerate(piv[-1]):poly[()][d+j]-=x*y
    basis=sorted(set(piv))
    sizes=[piv.count(t) for t in basis]
    actions=Counter()
    fields=set()
    for b in range(v.n):
        if b>=v.inv[b]:continue
        key=b,v.inv[b]
        fields.add(key)
        B=[0]*len(basis)
        for i in range(v.n):
            w=2*vec(i,b)
            assert w==2*vec(i,v.inv[b])
            for d,x in enumerate(piv[i]):poly[key][d]-=2*w*x
            B[basis.index(piv[i])]+=w
        assert not any(poly[key][3:]) and min(B)>=0
        actions[tuple(poly[key][:3]+B)]+=1
    assert sum(actions.values())==61 and sum(sizes)==123
    assert not any(poly[()][3:]) and poly[()][2]>0
    # F3 and F4 need only ordered squared norms. Denominator d!*scale^4.
    raw3=[0,0,0]
    raw4=0
    for u,t in poly.items():
        if not u or u in fields:continue
        d=len(u)
        num=prod(factorial(k) for k in Counter(u).values())
        assert d in [3,4] and not any(t[5-d:])
        if d==3:
            for a in range(2):
                for b in range(2):raw3[a+b]+=num*t[a]*t[b]
        else:raw4+=num*t[0]**2
    return dict(scale=v.scale,labels=len(wick),row_norm_count=count,pivots=basis,sizes=sizes,
                mean=poly[()][:3],actions=[[s,list(u[:3]),list(u[3:])] for u,s in sorted(actions.items())],
                cubics=raw3,fourths=raw4)
if __name__=='__main__':print(json.dumps(run(),indent=1))
