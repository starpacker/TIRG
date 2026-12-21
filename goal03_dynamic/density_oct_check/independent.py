"""Cartesian orbit enumeration and independent weighted counts."""
from pathlib import Path
from itertools import product,permutations,combinations,combinations_with_replacement
from collections import Counter,defaultdict
from math import factorial,prod,ceil
from functools import cache
from fractions import Fraction as F
import sys,hashlib,struct,gzip,json
import numpy as np
here=Path(__file__).resolve().parent
root=here.parent
def config(p):return json.loads((root/(p+'.json')).read_bytes())
def receipt(name,value):
    fn=here/(name+'.json')
    if '--write'in sys.argv:
        with fn.open('x',encoding='ascii')as f:json.dump(value,f,indent=1);f.write('\n')
    else:assert json.loads(fn.read_bytes())==value
    print(json.dumps(value,indent=1))
def digest(path):
    h=hashlib.sha256()
    with path.open('rb')as f:
        while part:=f.read(1<<22):h.update(part)
    return h.hexdigest()
def mag(k):return sum(i*i for i in k)
V=[k for k in product(range(-3,4),repeat=3)if mag(k)<=9]
Z=(0,0,0)
num={v:i for i,v in enumerate(V)}
q=[1487+4500*mag(k)for k in V]
G=[bytes.maketrans(bytes(range(123)),bytes(num[tuple(z*x[j]for z,j in zip(s,p))]for x in V))
    for p in permutations(range(3))for s in product([-1,1],repeat=3)]
assert len(V)==123 and num[Z]==61 and len(set(G))==48
def orbit(H):return {bytes(sorted(H.translate(g)))for g in G}
def total(H):return tuple(map(sum,zip(Z,*(V[i]for i in H))))
def opp(u):return tuple(-x for x in u)
def rate(H):return sum(q[i]for i in H)
def multi(H):return prod(factorial(v)for v in Counter(H).values())
@cache
def pair():
    d=defaultdict(list)
    for A in combinations_with_replacement(range(123),2):d[total(A)].append(A)
    return d

def cycles(g):
    used=set()
    L=[]
    for i in range(123):
        if i not in used:
            z=[]
            while i not in used:used.add(i);z.append(i);i=g[i]
            L.append(z)
    return L
def triple_reps():
    seen=set()
    result={}
    for A in combinations_with_replacement(range(123),3):
        v=bytes(A)
        if v in seen or total(A)not in num:continue
        T=orbit(v)
        result[v]=len(T)
        seen.update(T)
    assert sum(result.values())==len(seen)==100866 and len(result)==2492
    return result
def fixed(g,trip):
    B=np.zeros((7,37,37,37),dtype=np.int64)
    B[0,18,18,18]=1
    lookup={}
    for C in cycles(g):
        d=len(C)
        for i in C:lookup[i]=C
        p=total(C)
        if d>6:continue
        A=tuple(slice(max(0,x),min(37,37+x))for x in p)
        Y=tuple(slice(max(0,-x),min(37,37-x))for x in p)
        for n in range(d,7):B[(n,*A)]+=B[(n-d,*Y)]
    def find(n,p):return int(B[n,18-p[0],18-p[1],18-p[2]])
    contexts=singles=pairs=updates=0
    for p,X in pair().items():
        n=find(6,p)
        contexts+=n
        singles+=n*(p in num)
        pairs+=n*len(X)
    for A,m in trip.items():
        used=Counter()
        for i in A:used[i]+=1
        H=[]
        for i in A:
            if not used[i]:continue
            C=lookup[i]
            H+=C*max(used[j]for j in C)
            for j in C:used[j]=0
        if len(H)<=8:updates+=m*find(8-len(H),total(H))
    weight7=weight8=0
    if g[:123]==bytes(range(123)):
        # 1+m_u(W) counts every possible number of extra u legs in W.
        for k in range(123):
            for j in range(7):
                p=total([k]*(j+1))
                if max(map(abs,p))<=3*(6-j):weight7+=find(6-j,p)
        # (1+m_u)(1+m_v) or binom(m_u+2,2) counts two independent
        # allocations of extra copies, including the case of equal u,v.
        for i,j in combinations_with_replacement(range(123),2):
            for a in range(7):
                for b in range(7-a):
                    p=total([i]*(1+a)+[j]*(1+b))
                    if max(map(abs,p))<=3*(6-a-b):weight8+=find(6-a-b,p)
    return contexts,singles,pairs,updates,weight7,weight8
def totals():
    trip=triple_reps()
    t=[0]*4
    for g in G:
        row=fixed(g,trip)
        if g[:123]==bytes(range(123)):raw=row
        for i,n in enumerate(row[:4]):t[i]+=n
    assert all(n%48==0 for n in t)
    contexts,singles,pairs,updates=[n//48 for n in t]
    B=config('density_oct/basis')
    assert B['contexts']==contexts and B['incidences']==pairs and B['oriented_edges']==raw[2]
    assert config('density_oct/six')['updates']==updates
    assert raw[4]==7*112032328 and raw[5]==28*B['oriented_words']
    return dict(contexts=contexts,full_lift_updates=updates,raw_contexts=raw[0],raw_triples=raw[3],
           max_pairs=max(map(len,pair().values())),edges=pairs,sevens=singles,weighted=raw[5],
           weighted7=raw[4],mass48=28*48*B['octets'])
if __name__=='__main__':receipt('totals',totals())
