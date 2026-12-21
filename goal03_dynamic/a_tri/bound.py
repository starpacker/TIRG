"""One stationary generator step. Re-expand exactly over a certified comparison coupling."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial as fac,comb,ceil,isqrt
from collections import Counter,defaultdict
from functools import cache
from itertools import product
import json,sys
here=Path(__file__).resolve().parent
for f in ['free_mean','static_bridge']:sys.path.insert(0,str(here.parent/f))
import inputs
import stein as S
assert S.here==here.parent/'static_bridge' and inputs.here==here.parent/'free_mean'
A=inputs.install.set_angles()
T=10**23
def upper(x):
    y=ceil(x*T)
    if y<0:return f'-{(-y)//T}.{(-y)%T:023d}'
    return f'{y//T}.{y%T:023d}'
def lower(x):return '-'+upper(-x) if x<0 else upper(F(int(x*T),T))
def root(x):
    return F(1+isqrt(ceil(x*T*T)-1),T) if x>0 else F()
def read(n):return json.loads((here.parent/(n+'.json')).read_bytes())
tags={i:S.canon(s) for s,i in S.target().items() if i in ('T1','T2','H0','H1','H2','H3','H4')}
bounds=read('static_bridge/cert')
unit=10**6
@cache
def column(name):
    H=tags[name]
    D=S.action(H)
    D[H]+=S.rate(H)
    return {k:F(v)/S.rate(H)*unit for k,v in D.items() if v}
def assembly(names):
    r=Counter()
    for name in names:
        c=F(bounds[name][0])
        for k,w in column(name).items():r[k]+=w*c
    return r
@cache
def meta(H):
    z=H.count(S.zero)
    ha=tuple(sorted(S.q[i]-S.m for i in H if i!=S.zero))
    return z,ha,S.var(H)
@cache
def jet(z,ha,exp):
    # Reciprocal cost K^{-exp} for the transverse derivative slots.
    e=[F(1)]
    if exp=='mean':
        m=Counter({(0,0):F(1)})
        for k in ha:
            m.update({(b+1,r+k):w*(k+S.m) for (b,r),w in m.items()})
        e+=[F()]*len(ha)
        for (b,r),w in m.items():
            if b:e[b]+=w*b/r
    else:
        for k in ha:
            w=(k+S.m)*A.power(1/k,exp)
            e=[e[0]]+[a+b*w for a,b in zip(e[1:]+[F()],e)]
    return {(g,b,len(ha)+z-g-b):comb(z,g)*S.m**g*e[b]/(fac(g)*fac(b))
            for g,b in product(range(z+1),range(len(e))) if g+b}
def data(rows,exp):
    C=defaultdict(F)
    D=defaultdict(F)
    for H,f in rows.items():
        if not H or not f:continue
        z,ha,rr=meta(H)
        C[z,ha]+=f*f*rr
    for (z,ha),v in C.items():
        for label,k in jet(z,ha,exp).items():D[label]+=v*k
    ans=defaultdict(dict)
    for (g,b,d),v in D.items():ans[g,b][d]=v
    return ans
@cache
def weight(g,b,p,exp):return A.displacement(g,b,p,1 if exp=='mean' else b*exp)
def price(g,b,v,exp):
    j=g+b
    candidates=[]
    for p in range(j+j%2, min(2*j,14)+1,2):
        if j==p and any(v):continue
        u=F(j,p-j) if p>j else F(1)
        cost=weight(g,b,p,exp)*root(sum(z*u**d for d,z in v.items()))
        candidates.append((cost,p))
    return min(candidates)
