"""Independent direct sum over labelled Wick pairings by fresh-to-fresh count."""
from pathlib import Path
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_oct_check'))
from independent import *
from math import lcm
from itertools import combinations_with_replacement
S=576
U=1500
def inputs(n):
    p=num[(1,0,0)];a=num[(0,1,0)];b=num[(-1,-1,0)]
    W=[[],[p,122-p],[p,a,b],[p,a,b,122-p,122-a,122-b]]
    A={}
    for j,H in enumerate(W):
        R=orbit(bytes(H+[61]*(n-len(H))))
        w=F(S*(3*j-5),(j+1)*len(R))
        assert w.denominator==1
        for u in R:
            assert u not in A and total(u)==Z
            A[u]=int(w)
    return A
@cache
def terms(x,r):
    out=[]
    for P in combinations_with_replacement(range(123),r-1):
        p=total(P)
        last=num.get(tuple(a-b for a,b in zip(V[x],p)),-1)
        if last<P[-1]:continue
        A=bytes((*P,last))
        n=len(set(permutations(A)))
        if r==2:
            a,b=(V[k]for k in A)
            t=-270*sum(i*j for i,j in zip(a,b))-618
        else:assert r==3;t=-250
        out.append((A,n*t))
    return out
def expand(n,r):
    out=defaultdict(list)
    for H,v in inputs(n-r+1).items():
        for x,numx in Counter(H).items():
            P=H.replace(bytes([x]),b'',1)
            for A,w in terms(x,r):
                J=bytes(sorted(P+A))
                out[J].append((A,w*v*numx))
    return out
@cache
def local(m,a,b):
    # Choose the partner of one labelled left fresh slot.
    if not a or not b:return (factorial(m),)
    y=[0]*(min(a,b)+1)
    for i,c in enumerate(local(m-1,a-1,b-1)):y[i+1]+=b*c
    if b<m:
        for i,c in enumerate(local(m-1,a-1,b)):y[i]+=(m-b)*c
    return tuple(y)
@cache
def poly(profile):
    z=[1]
    for m,a,b in profile:
        p=local(m,a,b)
        t=[0]*(len(z)+len(p)-1)
        for i,x in enumerate(z):
            for j,y in enumerate(p):t[i+j]+=x*y
        z=t
    assert sum(z)==prod(factorial(m)for m,a,b in profile)
    return tuple(z)
def evaluate(n,r,s,X,Y):
    rows=[Counter()for _ in range(1+min(r,s))]
    calls=0
    for J,A in X.items():
        if J not in Y:continue
        Q=tuple(sorted(q[i]for i in J))
        counts=list(Counter(J).items())
        for a,x in A:
            for b,y in Y[J]:
                profile=tuple(sorted((m,a.count(i),b.count(i))for i,m in counts))
                for j,f in enumerate(poly(profile)):
                    if f:rows[j][Q]+=x*y*f
                calls+=1
    T=[]
    for layer in rows:
        t=sum((F(z*500**(n+1),S**2*U**2*prod(Q)*sum(Q))for Q,z in layer.items()),F())
        T.append(t)
    return dict(raw_outputs=[len(X),len(Y)],products=calls,by_shared=[str(v)for v in T],
                total=str(sum(T)),decimal=[float(v)for v in T])
def run():
    ref=config('density_signed/exact')
    stats={}
    def check(n,r,s,X,Y):
        key=f'{n}_{r}_{s}'
        item=evaluate(n,r,s,X,Y)
        assert item['by_shared']==ref[key]['by_shared']and item['total']==ref[key]['total']
        stats[key]=item
        print(key,item['raw_outputs'],item['products'],item['decimal'],flush=True)
    X=expand(10,3);check(10,3,3,X,X)
    del X
    X=expand(9,3);Y=expand(9,2)
    check(9,3,3,X,X);check(9,3,2,X,Y);check(9,2,2,Y,Y)
    return stats
if __name__=='__main__':
    result=run()
    p=home/'direct.json'
    if '--write'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert result==json.loads(p.read_bytes())
