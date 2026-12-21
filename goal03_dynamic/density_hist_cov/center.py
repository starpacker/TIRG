"""Directed moments of xi = i_(D-U) H on the three observed shells."""
from pathlib import Path
from collections import Counter
from itertools import combinations
from math import prod,comb,factorial as fac,ceil
from fractions import Fraction as F
import json,sys
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/p) for p in ['density_phase_reverse','density_phase_force']]
import fock
# In a fresh process, retain a_tri/check under its previous users only.
sys.modules.pop("check",None)
import center_poly as p
assert Path(p.hodge.__file__).resolve()==here.parent/'hodge_force'/'check.py'

def bins(V,t):
    rows={}
    for d in range(1,5):
        q=[Counter()for i in range(d+1)]
        for H,v in V.items():
            if len(H)!=d:continue
            assert tuple(sum(h[i]for h in H)for i in range(3))==t
            m=v*v*prod(fac(i)for i in Counter(H).values())/prod(p.q[k]for k in H)
            key=[x*1024+y*32+z for x,y,z in H]
            for j,b in enumerate(q):
                for I in combinations(key,j):
                    b[sum(I)]+=ceil(10**36*m)
        rows[d]=[{i:F(x,10**36*fac(d)*comb(d,j))for i,x in b.items()}for j,b in enumerate(q)]
    return rows
def calculate():
    p.hodge.verify_projection(); assert not p.hodge.raw
    inp=p.load('density_multiplier_t/inputs.json')['moments']
    out={};s2=s4=F()
    for k,axis in [(p.a,'(0, 0, 1)'),(p.d,'(0, 1, 1)'),(p.c,'(0, 1, 2)')]:
        V=p.poly(k)
        B=bins(V,k)
        two=p.cov(V);four=p.walk(B);eight=fock.rbound(B)
        assert two<=F(inp[axis]['2'])**2
        r4=min(F(inp[axis]['4'])**4,four)
        r8=min(F(inp[axis]['8'])**8,eight)
        assert r4*r4*(1+p.sigma*p.sigma)<=r8
        m2=two+p.sigma*p.sq(r4-two*two)
        m4=r4+p.sigma*p.sq(r8-r4*r4)
        s2+=2*m2;s4+=2*p.sq(m4)
        out[str(p.K[k])]=dict(gauss2=p.fmt(two),gauss4=p.fmt(four),gauss8=p.fmt(eight),
                      mu2=p.fmt(m2),mu4=p.fmt(m4),rms=p.fmt(p.sq(m2)),L4=p.fmt(p.sq(p.sq(m4))))
    return dict(shell=out,rms=p.fmt(p.sq(s2)),L4=p.fmt(p.sq(s4)))
if __name__=='__main__':
    d=calculate()
    print(json.dumps(d,indent=1))
    f=here/'center.json'
    if '--write' in sys.argv:
        with f.open('x',encoding='ascii')as w:json.dump(d,w,indent=2);w.write('\n')
    else:assert d==json.loads(f.read_bytes())
