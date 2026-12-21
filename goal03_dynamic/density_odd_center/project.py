"""Visible part of the explicit second Hodge gradient and integrated hidden primitive."""
from pathlib import Path
import sys
work=Path(__file__).resolve().parent
sys.path[:0]=[str(work.parent/x)for x in ('density_hidden_stein','density_hodge_second')]
from flow import *
import forms
from itertools import combinations_with_replacement
from math import gcd
def norm(z,k):
    D=bins(z,k)
    x=cov(z);y=p.walk(D)
    return dict(mass=fmt(x),four=fmt(y),mu2=fmt(x+sigma*sq(y-x*x)))
def polys():
    # expand one unwhitened P for each of three nonzero visible outputs
    table={}
    for W,_ in forms.reps():
        p0=forms.slots(W)[0]
        if not p0:continue
        M=bytes(forms.index[x]for x in W)
        mult=fac(len(W)-1)
        if not any(K[x] in (9,18,45) for x in W):continue
        for R in forms.images(M):
            table[R]=p0
    out={}
    for k in view('A'):
        z=Counter()
        slot=forms.index[neg(k)]
        for W,t in table.items():
            if slot not in W:continue
            i=W.index(slot)
            L=tuple(forms.vectors[j]for j in W[:i]+W[i+1:])
            z[L]=t*fac(len(L))/prod(fac(m) for m in Counter(L).values())
        yield k,z
def pixels():
    out={}
    for k,z in polys():
        y=norm(z,k);y['four_sq']=fmt(fourth(z,k));y['words']=len(z)
        y['linear']=str(z[k,])
        z.pop((k,))
        y['nonlinear']=norm(z,k)
        out[str(K[k])]=y
    return out
if __name__=='__main__':
    z=pixels()
    print(json.dumps(z,indent=1))
    if (work/'center.json').is_file():assert z==json.loads((work/'center.json').read_bytes())
