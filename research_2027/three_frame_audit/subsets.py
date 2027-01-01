"""Exact finite checks of the countable construction in SUBSETS_ZH.md."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def require(condition, why):
    if not condition:
        raise ArithmeticError(why)


def check(name, letters, raw):
    triples = list(product(range(letters), repeat=3))
    pairs = list(product(range(letters), repeat=2))
    R = {i:F(raw.get(i,0),sum(raw.values())) for i in triples}
    mu = {(a,b):sum(R[a,b,c] for c in range(letters)) for a,b in pairs}
    for a,b,c in triples:
        require(R[a,b,c]==R[c,b,a] and mu[a,b]==mu[b,a], "symmetry")
    t = {(a,b):R[a,b,a]/mu[a,b] for a,b in pairs if mu[a,b]}
    require(min(t.values())>0, "return")
    l = defaultdict(F, {(a,b):min(t[a,b],t[b,a])/4 for a,b in t})
    q = {(a,b):mu[a,b]/(1+2*l[a,b]) for a,b in pairs}
    d = {(a,b,c):1+l[a,b]+l[b,c] for a,b,c in triples}
    Q = defaultdict(F)
    for a,b,c in triples:
        if a!=c:
            Q[a,b,c] = R[a,b,c]/(1+2*l[a,b]*l[b,c]/d[a,b,c])
    for a,b in pairs:
        Q[a,b,a] = q[a,b]-sum(Q[a,b,c] for c in range(letters) if a!=c)
    require(min(Q.values())>=0, "negative weight")
    pi = {s:Q[s]*d[s] for s in triples if Q[s]}
    require(sum(pi.values())==1,"mass")
    P = {s:defaultdict(F) for s in pi}
    for s in pi:
        a,b,c = s
        for e in range(letters):
            if Q[b,c,e]:
                P[s][b,c,e] += (1+l[b,c])/d[s]*Q[b,c,e]/q[b,c]
            if Q[e,a,b]:
                P[s][e,a,b] += l[a,b]/d[s]*Q[e,a,b]/q[a,b]
        require(sum(P[s].values())==1,"row")
    incoming = defaultdict(F)
    out = defaultdict(F)
    for x in pi:
        for y,p in P[x].items():
            require(x in P[y],"support")
            incoming[y] += pi[x]*p
            for z,r in P[y].items():
                out[x[1],y[1],z[1]] += pi[x]*p*r
    require(pi==incoming, "stationarity")
    require(all(out[i]==R[i] for i in triples), "triple mismatch")
    print(name,"states",len(pi),"positive_triples",sum(v>0 for v in R.values()),
          "min_return",str(min(t.values())),"max_error",max(abs(out[i]-R[i]) for i in triples))


if __name__=="__main__":
    # Generate reversible tables by symmetrising cyclic three-word counts.
    for name, n, word in [("sparse",4,[0,1,0,2,1,2,0,1,0,2,0]),
                          ("dense",4,[0,3,3,2,1,0,1,2,3,0,1,0,0,0,1])]:
        R=defaultdict(int)
        for i in range(len(word)):
            key=(word[i-2],word[i-1],word[i])
            R[key]+=67
            R[key[::-1]]+=67
        for a,b in product(range(n),repeat=2):
            if name=="dense" or any(R[a,b,c] or R[b,a,c] for c in range(n)):
                R[a,b,a]+=1+a+b
        if name=="dense":
            for x in product(range(n),repeat=3):
                R[x]+=1
        check(name,n,R)
