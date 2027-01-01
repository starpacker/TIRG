"""Finite exact checks of the codeword challenge in TRADEOFF_ZH.md.
The theorem takes r=exp(-10 N). Here use rational r to test the identities.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


def check(q, repeat, r):
    words = [tuple((-1)**((a & x).bit_count() % 2) for x in range(1, q))*repeat
             for a in range(q)]
    n = len(words[0])
    def corr(i, j):
        return Q(sum(x*y for x,y in zip(words[i],words[j])), n)
    if any(corr(i,j) != (1 if i==j else -Q(1,q-1))
           for i,j in product(range(q), repeat=2)):
        raise ArithmeticError("code geometry")

    states = [(a,b,c) for a,b,c in product(range(q), repeat=3) if a!=c]
    kernel = {s:defaultdict(Q) for s in states}
    for a,b,c in states:
        for d in range(q):
            if d!=b:
                kernel[a,b,c][b,c,d] += (1-r)/(q-1)
                kernel[a,b,c][d,a,b] += r/(q-1)

    reverse = {s:defaultdict(Q) for s in states}
    for s,row in kernel.items():
        for t,p in row.items():
            reverse[t][s] += p
    triples = defaultdict(Q)
    for s in states:
        if sum(reverse[s].values())!=1 or sum(kernel[s].values())!=1:
            raise ArithmeticError("stationarity")
        if reverse[s] != {t[::-1]:p for t,p in kernel[s[::-1]].items()}:
            raise ArithmeticError("reflection")
        for i,x in reverse[s].items():
            for j,y in kernel[s].items():
                triples[i[1],s[1],j[1]] += x*y/len(states)
    eq = 2*r*(1-r)
    for (a,b,c),p in triples.items():
        if p != (eq if a==c else (1-eq)/(q-1))/q**2:
            raise ArithmeticError("triple law")
    tv = sum(abs(p-Q(1,q**3)) for p in triples.values())/2
    if len(triples)!=q**3 or tv!=Q(1,q)-eq:
        raise ArithmeticError("distance")
    mean = -sum(p*corr(a,c) for (a,b,c),p in triples.items())
    if mean != (1-eq)/(q-1)-eq:
        raise ArithmeticError("mean")
    print("q",q,"N",n,"r",r,"same",eq,"TV",tv,"EF",mean)


if __name__=="__main__":
    for q in (4,8):
        for repeat in (1,4):
            check(q,repeat,Q(1,2**(repeat*(q-1)+4)))
