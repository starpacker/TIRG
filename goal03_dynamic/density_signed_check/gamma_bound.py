"""Deterministic signless upper envelope for roundoff of signed monomial products."""
from direct import *
from math import comb,isqrt

def upper(t,d=22):
    return str(-(-t*10**d//1)//10**d)+'.'+str((-(-t*10**d//1))%10**d).zfill(d)
def sqrt(t):
    return F(isqrt((t.numerator*10**48-1)//t.denominator)+1,10**24)if t else F()
def coefficient(n,r):
    h=n-r+1
    C={}
    for i,x in enumerate(V):
        if tuple(sorted(map(abs,x)))!=x:continue
        raw=Counter()
        for A,v in terms(i,r):
            p=factorial(r)//multi(A)
            assert v%p==0
            raw[tuple(sorted(q[j]for j in A))]+=v*v//p
        total=sum(F(y*500**(r+1),U**2*prod(L)*(sum(L)+1487*(h-1))) for L,y in raw.items())
        C[i]=total*factorial(r)*comb(n,r)
    return C
def constants():
    C={};rec={}
    for n,r in ((9,2),(9,3),(10,3)):
        x=coefficient(n,r)
        C[n,r]=max(x.values())
        rec[f'{n}_{r}']=dict(max=upper(C[n,r]),by_mode={str(j):upper(t)for j,t in x.items()})
    return C,rec
def prices(E7,E8,C,depth):
    rho=F(depth,(1<<53)-depth)
    g10=C[10,3]*E8
    g9=(sqrt(C[9,3]*E7)+sqrt(C[9,2]*E8))**2
    return dict(depth=depth,rho=upper(rho),gram_upper=[upper(g9),upper(g10)],
          square_errors=[upper(rho*g9),upper(rho*g10)],norm_errors=[upper(sqrt(rho*g9)),upper(sqrt(rho*g10))])
