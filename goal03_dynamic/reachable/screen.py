"""Sparse shell support of one insertion. No trajectory evaluations."""
import sys
from pathlib import Path
from itertools import combinations_with_replacement
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'gauge'))
from two import *
here=Path(__file__).resolve().parent
L=tuple(s.idof[x] for x in ((1,0,0),(-1,-1,0),(-1,-1,0),(1,2,0)))
def words(n):
    targets=defaultdict(list)
    for i in range(4):targets[L[i]].append(L[:i]+L[i+1:])
    for sub in combinations_with_replacement(range(123),n-4):
        t=tuple(sum(ball[i][j] for i in sub) for j in range(3))
        for h,v in targets.items():
            i=s.idof.get(tuple(u-b for u,b in zip(ball[h],t)))
            if i is not None and i>=sub[-1]:
                for rest in v:
                    yield orbit(tuple(sorted(rest+sub+(i,))))[0]
def space(n):
    for w in sorted(set(words(n))):
        for i,j,r in combinations(sorted(set(w)),3):
            M=list(w)
            for h in i,j,r:M.remove(h)
            yield i,j,r,tuple(M)
def sparse(n):
    d=defaultdict(list)
    col={}
    for t in space(n):
        terms={w:z for w,z in image(*t).items() if len(w)==n-1}
        if terms:
            col[t]=terms
            for w in terms:d[w].append(t)
    return d,col
def closure(d,col):
    done={}
    levels=[]
    left=set(d)
    while True:
        single=defaultdict(list)
        for key,rows in col.items():
            rest=rows.keys()&left
            if len(rest)==1:single[next(iter(rest))].append(key)
        if not single:break
        levels.append(len(single))
        done.update(single)
        left-=single.keys()
    return left,done,levels
if __name__=='__main__':
    for n in (5,6):
        d,col=sparse(n)
        left,done,levels=closure(d,col)
        w={t for t in table() if len(t)==n-1}
        print(n,len(d),len(col),len(left),levels,len(w-set(d)),len(left&w))
