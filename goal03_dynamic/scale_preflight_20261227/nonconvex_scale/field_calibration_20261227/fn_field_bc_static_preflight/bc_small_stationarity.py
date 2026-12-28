"""Exact projection onto six tiny, actual stationarity-zero sources. Reuses direct Wick code only."""
import bc_direct_wick as w
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import factorial,prod
from pathlib import Path
import json
b,c=w.b,w.c
def poly(*terms):
    z=defaultdict(F)
    for a,p in terms:w.addpoly(z,p,a)
    return {k:v for k,v in z.items() if v}
def fs(t):return {tuple(sorted((t,w.neg(t)))):F(1)}
def Lf(t):return poly((-2*w.q[t],fs(t)),(2,w.real_Xbar_D(t)))
Lb,Lc=Lf(b),Lf(c)
# build actual generator on tiny low-degree tests.
def Lprod(i,j):return poly((1,w.mul_small(Lf(i),(j,w.neg(j)))),(1,w.mul_small(Lf(j),(i,w.neg(i)))))
def Lsq(i):
    # Gamma(f,f)=2 S_i; generator product diffusion correction 2 Gamma
    return poly((2,w.mul_small(Lf(i),(i,w.neg(i)))),(4,fs(i)),(4,{():w.var[i]}))
def Ltri(legs):
    out=defaultdict(F)
    h=tuple(sorted(legs))
    # distinct non-conjugate, no Gamma pair contribution
    assert len(set(legs))==3 and all(w.neg(p) not in legs for p in legs)
    out[h]-=sum(w.q[x] for x in legs)
    for i,p in enumerate(legs):
        r=tuple(legs[j] for j in range(3) if i!=j)
        w.addpoly(out,w.mul_small(w.D(p),r))
    rr=defaultdict(F)
    for h,v in out.items():
        rr[h]+=v/2;rr[tuple(sorted(w.neg(x)for x in h))]+=v/2
    return {k:v for k,v in rr.items() if v}
raw=[poly((w.q[b],Lb),(-w.q[c],Lc)), Lprod(b,c),Lsq(b),Lsq(c),
     Ltri(((1,0,0),(0,1,0),(-1,-1,0))), # S_L
     Ltri(((1,0,0),(1,1,0),(-2,-1,0)))] # S_H
labels=['L(qb fb−qc fc)','L(fb fc)','L(fb²)','L(fc²)','L(S_L)','L(S_H)']
# Preserve exact zero Gaussian mean by subtracting Lb (actual stationarity zero).
assert Lb.get((),0)!=0
P=[]
for z in raw:
    p=poly((1,z),(-z.get((),0)/Lb[()],Lb))
    assert p.get((),0)==0
    P.append(p)
def inner(p,q):
    return sum(v*q.get(k,0)*prod(w.var[x]for x in k)*prod(factorial(n)for n in Counter(k).values())for k,v in p.items())
def solve(A,B):
    mat=[list(a)+[b]for a,b in zip(A,B)]
    n=len(B)
    for i in range(n):
        k=next(j for j in range(i,n)if mat[j][i])
        mat[i],mat[k]=mat[k],mat[i]
        a=mat[i][i];mat[i]=[x/a for x in mat[i]]
        for j in range(n):
            if j!=i:
                z=mat[j][i]
                if z:mat[j]=[x-z*y for x,y in zip(mat[j],mat[i])]
    return [row[-1]for row in mat]
G=[[inner(p,q)for q in P]for p in P]
Bv=[inner(w.P,p)for p in P]
alpha=solve(G,Bv)
res=poly((1,w.P),*((-a,p)for a,p in zip(alpha,P)))
assert res.get((),0)==0
assert all(inner(res,p)==0 for p in P)
n2=inner(res,res)
assert n2==w.norm2-sum(x*y for x,y in zip(alpha,Bv))
fee=w.sigma*w.sqrt_hi(n2)
out={'scope':'Exact original actual Mbc source minus six actual stationarity tests, Gaussian norm minimization, no new physical data',
     'labels':labels,'coefs_exact':[str(a)for a in alpha],'words':len(res),'reference_mean':str(res.get((),0)),
     'norm2_upper':w.upper(n2),'norm_upper':w.upper(w.sqrt_hi(n2)),'M_abs_upper':w.upper(fee),'Fprime_abs_upper':w.upper(2*fee),
     'h_linear_abs_upper':w.upper(F(2,250)*fee),'exact_norm2':str(n2),'exact_fee':str(fee)}
(Path(__file__).parent/'M_BC_STATIC_SMALL_STATIONARITY.json').write_text(json.dumps(out,indent=2)+'\n')
print({k:v for k,v in out.items()if k not in ('coefs_exact','exact_norm2','exact_fee')})
