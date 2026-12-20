"""Wick Taylor prices with the common displacement coupling and exact momentum blocks."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import comb,factorial,prod,isqrt,ceil
import json,gzip
from static_price import HERE,DEN,ball,K,q,fmt

assert __debug__
row=json.loads((HERE.parent/'t228'/'checked.json').read_bytes())['sharp_displacement']
W=F(json.loads((HERE.parent/'ten'/'radii.json').read_bytes(),parse_float=str)['W']['6'])
eps=F('.02')
J=[F(row['shell_prices'].get(str(k),0))+eps for k in K]
B=F(row['joint_budget_upper'])+eps*W**2
assert min(J)>0 and W==F('.4762')
unit=10**42


@lru_cache(None)
def root(x,n=2):
    x=F(x)
    a=ceil(x*unit**n)
    if not a:
        return F(0)
    if n==2:
        z=isqrt(a-1)+1
    else:
        lo,z=0,1<<((a.bit_length()+n-1)//n)
        while z-lo>1:
            y=(z+lo)//2
            if y**n>=a:
                z=y
            else:
                lo=y
    assert (z-1)**n<a<=z**n
    return F(z,unit)


@lru_cache(None)
def powup(x,p):
    p=F(p)
    return root(x**p.numerator,p.denominator)


def shell(I):
    return tuple(sorted(abs(sum(ball[i][axis] for i in I)) for axis in range(3)))


@lru_cache(None)
def size(s):
    return (2**(3-s.count(0)))*6//prod(factorial(n) for n in Counter(s).values())


@lru_cache(None)
def hermite(m,r):
    if r<=2 or m==0:
        return F(1)
    if r==3:
        return root(hermite(m,4)**2,3)
    # Count Gaussian pairings of r blocks of length m without internal pairs,
    # via He_n * He_m. Divide by the number for r/2 independent block pairs.
    assert r%2==0
    t={0:1}
    for _ in range(r):
        y=Counter()
        for k,v in t.items():
            for i in range(min(k,m)+1):
                y[k+m-2*i]+=v*comb(k,i)*comb(m,i)*factorial(i)
        t=y
    return root(F(t[0],factorial(m)**(r//2)),r)


def exponents(j,m):
    # a determines the power of the norm weighted by J, r the L^r price.
    if not m:
        return [(F(min(1,F(6-j,2))),2)]
    return {1:[(F(1),2)],2:[(F(1,2),2),(F(1),3)],
            3:[(F(1,2),3),(F(3,4),4),(F(1),6)],
            4:[(F(1,4),4),(F(1,2),6),(F(3,4),12)]}[j]


@lru_cache(None)
def jmean(I):
    return sum(J[i] for i in I)/len(I)


def add_poly(cache,M):
    # Labeled subsets give the Taylor multiplicity, even for repeated labels.
    d=len(M)
    mult=prod(factorial(v) for v in Counter(M).values())
    for j in range(1,d+1):
        m=d-j
        for ids in combinations(range(d),j):
            I=tuple(M[i] for i in ids)
            L=[M[i] for i in range(d) if i not in ids]
            base=F(mult,factorial(j))/prod(q[i] for i in L)
            for a,r in exponents(j,m):
                cache[j,m,a,r,None]+=base*powup(1/jmean(I),a)
            if not m and j>=2:
                n=1 if j<4 else 2
                for x in combinations(range(j),n):
                    T=tuple(I[i] for i in x)
                    p=shell(T)
                    a=F(2) if j==2 else F(min(1,F(6-j,2)))
                    den=1/(J[I[0]]*J[I[1]]) if j==2 else powup(1/jmean(T),a)
                    cache[j,m,a,2,p]+=base*den/comb(j,n)/size(p)
            if m==1 and j==4:
                for x in combinations(range(4),2):
                    T=tuple(I[i] for i in x)
                    R=tuple(I[i] for i in range(4) if i not in x)
                    p=shell(T)
                    den=powup(1/(jmean(T)*jmean(R)),F(1,8))
                    cache[j,m,F(1,4),4,p]+=base*den/6/size(p)


def cost(cache):
    result={}
    for (j,m,a,r,p),b in cache.items():
        if p is None:
            norm=hermite(m,r)*root(F(b,unit))
        elif m==0:
            norm=root(F(b,unit))
        else:
            continue
        key=(j,m,a,r,p is not None)
        value=norm*powup(B,a/2)*powup(W,j-a)
        result[key]=max(result.get(key,0),value)
    # For the random symmetric matrix on two + two slots,
    # E tr(A^4) <= 3 tr((E A^2)^2).
    trace=sum(size(p)*F(b,unit)**2 for (j,m,a,r,p),b in cache.items()
              if j==4 and m==1 and p is not None)
    result[4,1,F(1,4),4,True]=root(3*trace,4)*powup(B,F(1,8))*powup(W,F(15,4))
    best={}
    for (j,m,a,r,block),value in result.items():
        key=(j,m)
        if key not in best or best[key][0]>value:
            best[key]=value,str(a),r,block
    byj=[sum(v[0] for (k,m),v in best.items() if k==j) for j in range(1,6)]
    return sum(byj),[fmt(z,-1) for z in byj],{'%s,%s'%key:[fmt(v,-1),a,r,b] for key,(v,a,r,b) in sorted(best.items())}


def main():
    table=json.loads(gzip.decompress((HERE/'coefficients.json.gz').read_bytes()))
    assert table['modes']==[list(k) for k in ball] and table['unit']=='1e-24'
    group={'propagation':(2,3,4),'canonical_QA':(1,2,3,4),'total':(0,1,2,3,4),
           'trial_QA':(2,3,4,6),'trial_total':(2,3,4,5,6)}
    cache={name:Counter() for name in group}
    out={}
    for M,order,*v in table['rows']:
        if not M:
            zero=v
            continue
        T=defaultdict(F)
        add_poly(T,tuple(M))
        for name,cols in group.items():
            cap=max(abs(sum(v[2*i+j] for i in cols)) for j in (0,1))
            for key,b in T.items():
                cache[name][key]+=ceil(F(cap*cap*unit,DEN*DEN*order)*b)
    for name,cols in group.items():
        L,U=[F(sum(zero[2*i+j] for i in cols),DEN) for j in (0,1)]
        total,byj,terms=cost(cache[name])
        result=dict(upper_by_j=byj,upper=fmt(total,-1),physical=[fmt(L-total),fmt(U+total,-1)])
        if name=='trial_QA':
            result.update(detail_j_m=terms)
        out[name]=result
    return out


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
