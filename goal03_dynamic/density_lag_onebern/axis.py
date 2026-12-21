"""Self-contained fixed-momentum fourth moment. E[degree,node] = L2 energy, not norm."""
from pathlib import Path
from math import factorial,comb,sqrt
from functools import cache
from fractions import Fraction
import json
import numpy as np
@cache
def table(D,component):
    assert 1<=D<=11 and component in (1,2)
    file='contractions.json'if component==1 else'contractions2.json'
    data=json.loads(Path(__file__).with_name(file).read_bytes())
    C=np.zeros((D+1,D+1,2*D+1))
    for tag,(v,w)in data['overlap'].items():
        d,e,r=map(int,tag.split(','))
        if d>D:continue
        n=d+e-2*r
        a=comb(d,r)*comb(e,r)*factorial(r)
        C[d,e,n]=C[e,d,n]=a*sqrt(float(Fraction(v))*factorial(n)/factorial(d)/factorial(e))
    return C
def axis_bound(E,p,k,original=None):
    """k is total momentum as a triple in integer lattice units. original is an optional old (E,p) function."""
    E=np.asarray(E)
    assert p>=2 and not E[0].any()and E.ndim==2
    old=np.sqrt(((p-1.)**np.arange(len(E)))@E)if original is None else original(E,p)
    if p==2 or len(E)>12:return old
    axis={abs(int(i)) for i in k}&{1,2}
    if not axis:return old
    alpha=min(1.,2-4/p)
    scale=(p-1)/3 if p>=4 else 3**(alpha-1)
    U=np.sqrt(E*(scale**np.arange(len(E)))[:,None])
    for v in axis:
        C=table(len(E)-1,v)
        q=np.einsum('ijt,in,jn->tn',C,U,U,optimize=True)
        val=((q*q).sum(axis=0))**.25
        if p<4:val=val**alpha*np.sqrt((3.**(np.arange(len(E))*alpha))@E)**(1-alpha)
        old=np.minimum(old,val)
    return old
