"""Weighted Burnside count of rank-eight closed deletions, independently of the trial."""
from pathlib import Path
import sys, json, itertools
from collections import Counter,defaultdict
from math import comb,prod
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'cubic_control'))
import quick as q

def classes():
    G={g[:123]for g in q.trans}
    rev={h:bytes(h.index(i)for i in range(123))for h in G}
    todo=set(G)
    while todo:
        g=min(todo)
        conj={bytes(h[g[i]]for i in rev[h])for h in G}
        assert conj<=todo
        todo-=conj
        yield g,len(conj)

def cycles(g):
    left=set(range(123))
    while left:
        i=min(left)
        C=[]
        while i in left:
            C.append(i);left.remove(i);i=g[i]
        yield C
def multi(g):
    # Extra fixed words of length at most 5. 3*5 is the coordinate radius.
    B=np.zeros((6,31,31,31),np.int64)
    B[0,15,15,15]=1
    groups={}
    info={}
    for C in cycles(g):
        for i in C:groups[i]=C[0]
        d=len(C)
        p=tuple(map(sum,zip(*(q.X[i]for i in C))))
        info[C[0]]=d,sum(q.w[i]for i in C)
        if d>5:continue
        A=tuple(slice(max(0,x),min(31,31+x))for x in p)
        Y=tuple(slice(max(0,-x),min(31,31-x))for x in p)
        for n in range(d,6):B[(n,*A)]+=B[(n-d,*Y)]
    T=Counter()
    for n,i,j,k in zip(*B.nonzero()):
        p=(i-15)+64*(j-15)+4096*(k-15)
        T[int(n),int(p)]=int(B[n,i,j,k])
    return T,groups,info

def terms(A,T,groups,info):
    M=defaultdict(list)
    for i,r in Counter(A).items():M[groups[i]].append(r)
    L=8;P=0
    for h,r in M.items():
        m=max(r)
        d,p=info[h]
        L-=d*m;P-=p*m
        if L<0:return 0
    if L==0:
        if P:return 0
        return prod(comb(max(r),b)for r in M.values()for b in r)
    E={(L,P):1}
    for h,r in M.items():
        d,p=info[h]
        m=max(r)
        prev=0
        nxt=Counter()
        for j in range(L//d+1):
            v=prod(comb(m+j,b)for b in r)
            for (l,t),w in E.items():
                if l>=j*d:nxt[l-j*d,t-j*p]+=w*(v-prev)
            prev=v
        E=nxt
    return sum(a*T[k]for k,a in E.items())
def run():
    A={}
    for n in (3,4):
        A[n]=[u+(v,) for u in itertools.combinations_with_replacement(range(123),n-1)
                if (v:=q.ix.get(-sum(q.w[i]for i in u),-1))>=u[-1]]
    assert list(map(len,A.values()))==[1178,25491]
    table=[]
    paths=Counter()
    for g,w in classes():
        T,G,I=multi(g)
        if g==bytes(range(123)):assert [T[n,0]for n in range(6)]==[1,1,62,1178,25491,467909]
        z=[sum(terms(a,T,G,I)for a in A[n]) for n in A]
        table.append([w,z])
        for n,b in zip(A,z):paths[n]+=w*b
    assert all(v%48==0 for v in paths.values())and sum(w for w,z in table)==48
    visits=[paths[n]//48 for n in A]
    assert visits[1]%2==0
    return dict(classes=table,paths=visits,events=visits[0]+visits[1]//2,rows=31142228,tests=31142228*91)
if __name__=='__main__':
    result=run()
    print(json.dumps(result,indent=1))
    dest=here/'counts.json'
    if '--write'in sys.argv:
        with dest.open('x',encoding='ascii')as fp:json.dump(result,fp,indent=1);fp.write('\n')
    else:assert result==json.loads(dest.read_bytes())
