"""Exact Wick defect for the marked terminal block of the six-mean cut."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'cubic_control'))
import lift as c
from math import prod,comb,factorial as fac
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction as F
assert c.here==here.parent/'cubic_control'
slots=tuple(c.id0[k]for k in ((1,0,0),(1,2,0),(-1,-1,0),(-1,-1,0)))
ms=F('2.974')
dn=[0,2,4,6]
coeff=[15/ms**3,45/ms**2,15/ms,1]
@cache
def defect(word):
    R=Counter()
    for a,h in Counter(word).items():
        rem=word.replace(bytes([a]),b'',1)
        for n in range(4):
            split=Counter(bytes(rem[i] for i in p)for p in c.combinations(range(len(rem)),n))
            for C,t in split.items():
                old=rem
                for i in C:old=old.replace(bytes([i]),b'',1)
                for k in range(4-n):
                    for w,z in c.vertex(a,C,k):
                        if z:R[bytes(sorted(old+w))]+=z*t*h
    return {k:x for k,x in R.items()if x}
def image(labels):
    E=[bytes(sorted(slots[i]for i in range(4)if labels[i]==j))for j in sorted(set(labels))if j>=0]
    return tuple(g for g in c.trans if all(bytes(sorted(w.translate(g)))==w for w in E))
def late(labels):return bytes(sorted(slots[i]for i in range(4)if labels[i]<0))
def state(rows,grp):
    X={}
    for w in rows:
        if w not in X:
            o={bytes(sorted(w.translate(g)))for g in grp}
            z=(min(o),len(o))
            for x in o:X[x]=z
    return X
@cache
def gram(A,grp):
    # Cumulative covariance matrices, one per chaos.
    rep=[defect(bytes(sorted(A+bytes([c.Z])*n)))for n in dn]
    compressed=defaultdict(lambda:[0]*4)
    fold=state((z for r in rep for z in r),grp)
    for j,row in enumerate(rep):
        for w,v in row.items():compressed[fold[w]][j]+=v
    dist=defaultdict(lambda:[0]*16)
    for (w,t),u in compressed.items():
        den=prod(c.q[i]for i in w)*t
        fact=c.mul(w)*500**len(w)
        key=(len(w),den)
        for i,x in enumerate(u):
            if x:
                for j,y in enumerate(u):
                    if y:dist[key][4*i+j]+=x*y*fact
    ans=defaultdict(lambda:[F()]*16)
    for (n,d),row in dist.items():
        for j,x in enumerate(row):
            if x:ans[n][j]+=F(x,d)
    return {n:tuple(F(x*coeff[j//4]*coeff[j%4],c.B**2) for j,x in enumerate(row))for n,row in ans.items()}
def load(labels):return gram(late(labels),image(labels))
if __name__=='__main__':
    for lab in [(0,-1,-1,-1),(-1,-1,0,-1),(0,0,-1,-1),(-1,-1,-1,-1),(-1,0,0,0)]:
        G=load(lab)
        print(lab,len(image(lab)),float(sum(sum(x)for x in G.values()))**.5)
