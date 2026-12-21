"""Projection of the top static atoms on two zero-sum cumulant factors."""
from obstruction import record,above,floor,F,below,prod,comb,here,Counter,read
from itertools import product,combinations,combinations_with_replacement,permutations
from collections import defaultdict
from math import factorial as fac,ceil,isqrt
from functools import cache
import gzip,json
from pathlib import Path
import sys
O=(0,0,0)
waves=[x for x in product(range(-3,4),repeat=3)if sum(a*a for a in x)<=9]
idx={x:i for i,x in enumerate(waves)}
Z=idx[O]
assert len(waves)==123 and Z==61
lab=[(x*64+y)*64+z for x,y,z in waves]
q=[1487+4500*sum(j*j for j in x) for x in waves]
group=[bytes(idx[tuple(x[i]*j for i,j in zip(p,s))]for x in waves)+bytes(133)
       for p in permutations(range(3))for s in product([-1,1],repeat=3)]
cost=10**55
def rate(y):return sum(q[j]for j in y)
def mom(y):return sum(lab[j]for j in y)
def multiplicity(y):return prod(fac(n) for n in Counter(y).values())
def orbit(y):return {bytes(sorted(y.translate(g)))for g in group}
@cache
def canon(y):
    assert not mom(y)
    return min(orbit(y))
@cache
def suffix(r):
    tab=defaultdict(list)
    for t in combinations_with_replacement(range(123),r):
        if r>2 and mom(t)not in lab:continue
        tab[mom(t)].append((bytes(t),rate(t),fac(r)//multiplicity(t)))
    return tab
def atoms(d):
    tab=defaultdict(dict)
    with gzip.open(here.parent/'density_top'/('terms'+str(d)+'.json.gz'),'rt',encoding='ascii')as f:
        for h,t,x,y in json.load(f):
            b=bytes.fromhex(h)
            assert t not in tab[b] and x<=y and len(b) in (4,5)
            tab[b][t]=x,y
    return tab
def partitions(B,d):
    n=len(B);r=d-n
    for j in range(r+1):
        v=comb(r,j)
        for pos in combinations(range(n),d-4-j):
            a=bytes(B[i]for i in pos)
            b=bytes(B[i]for i in range(n)if i not in pos)
            X=suffix(j).get(-mom(a),())
            Y=suffix(r-j).get(-mom(b),())
            if not X or not Y:continue
            right=[(canon(bytes(sorted(b+y))),h,w)for y,h,w in Y]
            for x,t,c in X:
                u=canon(bytes(sorted(a+x)))
                for z,h,w in right:
                    if u.count(Z)+z.count(Z)>2:continue
                    yield u,z,t+h,v*c*w
def matrix(d):
    data=atoms(d)
    tab=Counter()
    err=Counter()
    count=0
    for B,labels in data.items():
        for i,j,t,n in partitions(B,d):
            x,y=labels.get(t,(0,0))
            count+=1
            tab[i,j]+=n*x
            err[i,j]+=n*(y-x)
    if d==8:
        assert all(tab[i,j]==tab[j,i]and err[i,j]==err[j,i]for i,j in tab)
    return count,{(i,j):(x,x+err[i,j])for (i,j),x in tab.items()if x or err[i,j]}
@cache
def weight(y):
    return F(multiplicity(y)*500**len(y),len(orbit(y))*prod(q[i]for i in y))
@cache
def lift(y):
    if len(y)==4:return F(-1)
    assert len(y)==3
    t=[(q[i]-1487)//500 for i in y]
    return 2*sum(q[i]*(F(sum(t)-2*k,100)-F('.412'))for i,k in zip(y,t))/rate(y)
@cache
def den(y):return prod(q[i]for i in y)
def interval(x,p):
    a,b=p
    return (a*x,b*x) if x>=0 else (b*x,a*x)
def upper(U):
    den0=10**20
    # A nonnegative entrywise majorant, alternating Schur test.
    rows=sorted({i for i,j in U})
    M=[(i,j,isqrt(F(w*den0**2).numerator//F(w*den0**2).denominator)+1)for (i,j),w in U.items()]
    x=Counter({i:den0 for i in rows})
    cap=None
    for _ in range(36):
        y=Counter()
        for i,j,v in M:y[j]+=v*x[i]
        z=Counter()
        for i,j,v in M:z[i]+=v*y[j]
        w=max(F(a,x[i])for i,a in z.items())
        cap=w if cap is None else min(cap,w)
        t=max(z.values())
        x=Counter({i:z[i]*den0//t+1 for i in rows})
    return F(isqrt(cap.numerator//cap.denominator)+1,den0)
def summary(d,atoms):
    A,B=Counter(),Counter()
    S=defaultdict(dict)
    for (i,j),(l,u)in atoms.items():
        a,b=interval(lift(i)*lift(j)*500**d/(den(i)*den(j)),(l,u))
        pair=i.count(Z),j.count(Z)
        A[pair]+=a;B[pair]+=b
        S[pair][i,j]=weight(i)*weight(j)*(F(max(abs(l),abs(u)),10**49))**2
    div=1+(d==8)
    scale=10**49*div
    return dict(group={str(k):dict(entries=len(v),operator=above(upper(v)),
            projection=[floor(A[k]/scale),above(B[k]/scale)])for k,v in sorted(S.items())},
            operator=above(upper({k:x for row in S.values()for k,x in row.items()})),
            projection=[floor(sum(A.values())/scale),above(sum(B.values())/scale)])
def run():
    allrows={}
    for d in (7,8):
        n,tab=matrix(d)
        allrows[str(d)]=dict(paths=n,entries=len(tab),**summary(d,tab))
    return allrows
if __name__=='__main__':record('products',run())
