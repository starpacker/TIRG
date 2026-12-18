"""Integer AM-GM allocations for the real Fourier 2->4 norm."""
from itertools import product,combinations_with_replacement
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from math import factorial
S=[u for u in product(range(-3,4),repeat=3) if sum(t*t for t in u)<=9]
shell=sorted(set(tuple(sorted(map(abs,u))) for u in S))
W=[135004904215092,125233418389838,99382201186184,66016844152131,116027669340530,91971406678001,72672393170618,107508421103564,85065922712221,67142659340122]
A=[W[shell.index(tuple(sorted(map(abs,u))))] for u in S]
def data():
    # Pair equivalence under signed coordinate permutations, exchange, and independent inversion.
    I={u:i for i,u in enumerate(S)}
    def pair(i,j):
        return min(tuple(sorted((min((a,b),(-a,-b)) for a,b in zip(x,y)))) for x,y in
                   ((i,j),(i,tuple(-z for z in j)),(j,i),(j,tuple(-z for z in i))))
    keys={}
    N=len(S)
    G=[[0]*N for _ in S]
    C=Counter()
    for i,j in product(range(N),repeat=2):
        r=pair(S[i],S[j])
        k=keys.setdefault(r,len(keys))
        G[i][j]=k
        C[k]+=A[i]**2*A[j]**2
    def joint(i,j,k,l):
        return tuple(sorted([tuple(sorted([G[i][j],G[k][l]])),tuple(sorted([G[i][k],G[j][l]])),tuple(sorted([G[i][l],G[j][k]]))]))
    Q=Counter()
    n=0
    for i,j,k in combinations_with_replacement(range(N),3):
        l=I.get(tuple(-x-y-z for x,y,z in zip(S[i],S[j],S[k])),-1)
        if l<k:continue
        m=24
        for t in Counter((i,j,k,l)).values():m//=factorial(t)
        Q[joint(i,j,k,l)]+=m*A[i]*A[j]*A[k]*A[l]
        n+=m
    assert sum(C.values())==sum(a*a for a in A)**2
    conv=Counter()
    for i,j in product(range(N),repeat=2):
        conv[tuple(a+b for a,b in zip(S[i],S[j]))]+=A[i]*A[j]
    assert sum(Q.values())==sum(x*x for x in conv.values())
    print('pairs',len(C),'quartet groups',len(Q),'tuples',n,'B lower',float(F(sum(Q.values()),sum(C.values()))))
    return C,Q
if __name__=='__main__':data()
