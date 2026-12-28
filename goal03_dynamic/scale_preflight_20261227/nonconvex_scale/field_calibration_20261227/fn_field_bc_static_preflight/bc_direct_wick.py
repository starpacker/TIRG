"""Exact small signed M_bc source in original Gaussian Wick coordinates; no old source replay."""
from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import product
from functools import lru_cache
from math import factorial,isqrt,prod
from pathlib import Path
import hashlib,json
ROOT=Path(__file__).resolve().parents[1]
O=(0,0,0)
K={a:9*sum(i*i for i in a) for a in product(range(-3,4),repeat=3) if sum(i*i for i in a)<=9}
q={a:F(k)+F('2.974') for a,k in K.items()}
var={a:1/v for a,v in q.items()}
m=F('.824')
e1=F('2.974')-1-(m*m+sum(var.values()))/2
neg=lambda a:tuple(-x for x in a)
sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
@lru_cache(None)
def pairs(t):
    return tuple((sub(t,c),c) for c in K if sub(t,c) in K)
def addpoly(P,Q,a=F(1)):
    for k,v in Q.items():P[k]+=a*v
# multiplication by finitely-many Wick legs, pair contractions only across factors.
# enumerate labelled positions in right factor and match remaining left slots at most once.
@lru_cache(None)
def wickprod(left,right):
    ans=defaultdict(F)
    def rec(j,remaining,free,coef):
        if j==len(right):
            ans[tuple(sorted(remaining+free))]+=coef
            return
        p=right[j]
        rec(j+1,remaining,free+(p,),coef)
        # repeated slots count separately (correct Wick multiplicity)
        for i,z in enumerate(remaining):
            if z==neg(p):
                rec(j+1,remaining[:i]+remaining[i+1:],free,coef*var[p])
    rec(0,left,(),F(1))
    return tuple(ans.items())
def mul_small(P,legs):
    out=defaultdict(F);legs=tuple(sorted(legs))
    for k,a in P.items():
        for h,c in wickprod(k,legs):out[h]+=a*c
    return {k:v for k,v in out.items() if v}
def D(t):
    out=defaultdict(F);out[(t,)]+=e1
    for p,r in pairs(t):
        out[tuple(sorted((p,r)))]+=F(K[p]+K[r]-K[t],100)-m/2
    for p in K:
        for a,b in pairs(sub(t,p)):
            out[tuple(sorted((p,a,b)))]-=F(1,6)
    return {k:v for k,v in out.items() if v}
def real_Xbar_D(t):
    p=mul_small(D(t),(neg(t),));n=defaultdict(F)
    for k,v in p.items():
        n[k]+=v/2
        n[tuple(sorted(neg(x) for x in k))]+=v/2
    return {k:v for k,v in n.items() if v}
b=(1,1,0);c=(1,2,0)
A=mul_small(real_Xbar_D(c),(b,neg(b)))
B=mul_small(real_Xbar_D(b),(c,neg(c)))
P=defaultdict(F);addpoly(P,A,2*q[b]/(q[b]+q[c]));addpoly(P,B,-2*q[c]/(q[b]+q[c]))
P={k:v for k,v in P.items() if v}
# actual expectation of P is Mbc, by true stationary Γ powers=0 and fixed reference centers 1/q.
# Reference Gaussian expectation must cancel exactly.
assert P.get((),0)==0
norm_ranks=defaultdict(F)
for k,v in P.items():
    assert P[tuple(sorted(neg(x) for x in k))]==v
    assert tuple(sum(x[j] for x in k) for j in range(3))==O
    weight=prod(var[x] for x in k)*prod(factorial(n) for n in Counter(k).values())
    norm_ranks[len(k)]+=v*v*weight
norm2=sum(norm_ranks.values())
tail=ROOT/'tirg_original_ca938c0/goal03_dynamic/density_prefix/tail.json'
sigma=F(json.loads(tail.read_text())['sigma'])
N=10**15
def sqrt_hi(x):
    a=F(isqrt((x*N*N).numerator//(x*N*N).denominator),N)
    return a if a*a==x else a+F(1,N)
def upper(x,k=12):
    n=10**k;a=-((-x.numerator*n)//x.denominator);return f'{a//n}.{a%n:0{k}d}'
fee=sigma*sqrt_hi(norm2)
out={'scope':'Original actual R3 static M_bc source exact Wick norm, true density sigma radius to original Gaussian; no physical data nor old source replay',
     'reference_center_exact':str(P.get((),0)),'source_words':len(P),
     'rank_norm2_upper':{str(k):upper(v) for k,v in sorted(norm_ranks.items())},
     'total_norm2_upper':upper(norm2),'norm_upper':upper(sqrt_hi(norm2)),
     'sigma':str(sigma),'M_bc_abs_upper':upper(fee),'Fprime_abs_upper':upper(2*fee),'h_linear_term_abs_upper':upper(F(2,250)*fee),
     'exact_norm2':str(norm2),'exact_fee':str(fee), 'tail_sha256':hashlib.sha256(tail.read_bytes()).hexdigest(),
     'not_proven':['M_bc sign','finite h arrow','pJ dominance']}
(Path(__file__).parent/'M_BC_STATIC_DIRECT_WICK.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if not k.startswith('exact')},indent=2))
