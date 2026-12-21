from fractions import Fraction as F
from itertools import product
from math import factorial,comb,ceil
from collections import Counter
from pathlib import Path
from functools import lru_cache
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'hodge_flow'))
from bound import I,q,K,sums,beta,h,ball,root,shell,size,rep,idof
def hermite(A,m):
    X=[F(1)]
    for _ in range(m):
        Y=[F()]*(len(X)+len(A)-1)
        for i,x in enumerate(X):
            for j,a in enumerate(A):
                if not x or not a:continue
                for k in range(min(i,j)+1):
                    Y[i+j-2*k]+=x*a*comb(i,k)*comb(j,k)*factorial(k)
        X=Y
    return X[0]

def chaos(A,m):
    return hermite([root(v*v/factorial(j)) for j,v in enumerate(A)],m)
def force_moments():
    r=(here.parents[1]/'goal03r16/validation.txt').read_text(encoding='utf-8').splitlines()
    R=next(t for t in r if t.startswith('R² ')).split()[1:]
    R2=[F(z)+F(1,10**12) for z in R]
    return {m:chaos(R2,m//2) for m in range(2,16,2)}
@lru_cache(None)
def kernel(k):
    q=[F('2.974')+x for x in k]
    n=len(k)-1
    y=[h.adj.e1]*2 if n==1 else [F(sum(k)-2*i,100)-beta/2 for i in k] if n==2 else [-F(1,6)]*4
    d=sum(t*(1+F(2,5)*j) for t,j in zip(q,k))+sum(q)**2-sum(t*t for t in q)
    return -n*sum(x*y for x,y in zip(q,y))/(2*d)
def mom(bins):
    A=[F()]*5
    for (n,a),tab in bins.items():
        for (m,b),other in bins.items():
            if n-a!=m-b:continue
            h=n-a
            v=sum(val*other[p]/size(p) for p,val in tab.items())
            A[a+b]+=root(v*comb(n,h)*comb(m,h)*comb(a+b,a))
    return {p:chaos(A,p//2) for p in range(2,32,2)}
def n_moments():
    bins={(n,a):Counter() for n in range(3) for a in range(n+1)}
    for i in I:
        if i!=rep((i,))[0]:continue
        cnt=size(shell((i,)))
        for t in product(I,repeat=2):
            l=idof.get(tuple(-a-b-c for a,b,c in zip(ball[i],ball[t[0]],ball[t[1]])))
            if l is None:continue
            v=2*kernel(tuple(sorted(K[x] for x in (i,l,*t))))**2*cnt/(q[t[0]]*q[t[1]])
            for a in range(3):
                bins[2,a][shell(t[:a])]+=v
        for j in I:
            l=sums[i][j]
            if l is None:continue
            v=kernel(tuple(sorted((K[i],K[j],K[l]))))**2*cnt/q[j]
            for a in (0,1):
                bins[1,a][shell((j,)[:a])]+=v
        bins[0,0][(0,0,0)]+=cnt*kernel((K[i],K[i]))**2
    return mom(bins)
def b_moments():
    A={(n,a):Counter() for n in (1,2) for a in range(n+1)}
    for k in I:
        if not K[k]:continue
        for a in range(2):
            A[1,a][shell((k,)[:a])]+=4*beta**2/(q[k]*K[k])
        for i in I:
            j=sums[k][122-i]
            if j is None:continue
            x=F(2,K[k])/(q[i]*q[j])
            for a in range(3):
                A[2,a][shell((i,j)[:a])]+=x
    return mom(A),{p:v/(4*beta**2)**(p//2) for p,v in mom({k:v for k,v in A.items() if k[0]==1}).items()}
