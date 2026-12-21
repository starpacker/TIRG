"""Exact event calculation for the loop-free low nonzero counts at raw uniform power 4."""
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction as F
from itertools import product,permutations,groupby,combinations,combinations_with_replacement
from pathlib import Path
from math import factorial as fac,prod,comb
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_sigma.propagation import legs,weights,zero,neg,dot,total,modes
assert __debug__
m=2974;D=250000;h=F(1,250);beta=F('.824')
lin=F(m,1000)-1-beta**2/2
q=lambda a:m+9000*dot(a,a)
pool=sorted({total(z)for n in (1,2,3)for z in combinations(legs,n)})
assert zero not in pool and set(pool)<=modes
def trim(p):return {k:v for k,v in p.items() if v}
def times(p,z):
    a=Counter()
    for (x,b,n),v in p.items():
        for (y,c,j),w in z.items():a[x+y,b+c,n+j]+=v*w
    return trim(a)
def move(p,z,scale,x=0,b=0):
    for (t,k,n),v in z.items():p[t+x,b+k,n]+=v*scale
@cache
def simplex(r,rates):
    # Increasing physical insertion times; permit repeated partial sums.
    S=Counter(-sum(rates[i:])for i in range(len(rates)+1))
    a=Counter()
    for b,n in S.items():
        v=[F(1)]+[F()]*(n-1)
        for c,l in S.items():
            if b==c:continue
            k=F(D,b-c)
            for j in range(l):
                # Divide power series by z + (b-c)/D.
                v[0]*=k
                for i in range(1,n):v[i]=k*(v[i]-v[i-1])
        for i,g in enumerate(v):
            deg=n-i-1
            if r:
                a[b-r*sum(rates),sum(rates),0]+=g/fac(deg)
            else:
                for j in range(deg+1):a[b,-b,j]+=g*(-1)**j*comb(deg,j)/fac(deg)
    return trim(a)
@cache
def shape(low,rates):
    p={(0,0,0):F(1)}
    for r,w in groupby(zip(low,reversed(rates)),lambda x:x[0]):
        p=times(p,simplex(r,tuple(a for _,a in w)))
    return p
def replace(a,idx,y):
    return tuple(sorted(tuple(k for n,k in enumerate(a)if n not in idx)+y))
@cache
def split(k,arity):
    return [x for x in combinations_with_replacement(pool,arity)if total(x)==k]
@cache
def events(a,z,code):
    # P1,P2,P3 preserve the number of nonzero legs. S2,S3 split a leg
    # into two nonzeros. U3 splits a leg into three. C is a nonzero
    # contraction, O a centered contact. All coefficients are ordered.
    if code=='P1':return [(a,z,0,lin*(len(a)+z))]
    if code=='P2':return [(a,z+1,m,-beta*F(2*len(a)+z,2))]
    if code=='P3':return [(a,z+2,2*m,-F(3*len(a)+z,6))]
    if code=='O':return [(a,z-2,-2*m,F(z*(z-1)))]if z>=2 else []
    if code=='C':return [(replace(a,(i,j),()),z,-2*q(x),F(2))
            for i,x in enumerate(a)for j,y in enumerate(a)if i<j and x==neg(y)]
    out=[]
    assert code in ('S2','S3','U3')
    width=3 if code=='U3'else 2
    e=int(code=='S3')
    for i,k in enumerate(a):
        for y in split(k,width):
            u=1/prod(F(fac(f))for f in Counter(y).values())
            v=(-beta-F(9,25)*dot(*y)if code=='S2'else F(-1))*u
            out.append((replace(a,(i,),y),z+e,sum(map(q,y))+e*m-q(k),v))
    return out
def schedules():
    # Exactly three D events. No contraction before generation
    # of an opposite or after the final D, the latter being at x.
    def perms(s):return sorted(set(permutations(s)))
    tabs={'2':[],'3':[],'4linear':perms(('P1','P3','P3')),
          '4quadratic':perms(('P2','P2','P3')),'4uniform':[]}
    for v in [('U3','P3','P3','C','C'),('S3','S3','P3','C','C')]:
        for t in perms(v):
            if t[-1]!='P3' or t[0]=='C':continue
            tabs['2'].append(t)
    for v in [('S2','P3','P3','C'),('S3','P2','P3','C')]:
        for t in perms(v):
            if t[-1][0]=='P'and t.index('C')>min(i for i,r in enumerate(t)if r[0]=='S'):
                tabs['3'].append(t)
    tabs['4uniform']=[t for t in perms(('P3','P3','P3','O'))if t[0]==t[-1]=='P3']
    return tabs
@cache
def trace(t,arrivals):
    state={((),0,()):F(1)}
    for j,e in enumerate(t):
        nxt=Counter()
        for (a,z,r),x in state.items():
            k=tuple(sorted(a+arrivals[j]))
            for b,y,f,v in events(k,z,e):
                if v:nxt[b,y,r+(f,)]+=v*x
        state=nxt
        if not state:break
    assert all(z==4 for a,z,r in state)
    return tuple((a,r[:-1],x)for (a,z,r),x in state.items()if x)
def raw():
    out=defaultdict(Counter)
    checks=Counter()
    plans=schedules()
    for T,w in weights().items():
        for p in range(max(T)):
            A=[j for j,v in enumerate(T)if v>p]
            early=tuple(sorted((legs[r],v)for r,v in enumerate(T)if v<=p))
            U=-sum((T[j]-p)*q(legs[j])for j in A)
            V=sum(q(legs[j])for j in A)
            for name,tab in plans.items():
                if len(early)>=int(name[0]):continue
                n=len(tab[0])-1
                for low in combinations_with_replacement(range(max(T)-p),n):
                    prev=max(T)
                    arrivals=[]
                    for a in (*reversed(low),0):
                        arrivals.append(tuple(sorted(k for k,v in zip(legs,T) if p+a<v<=prev)))
                        prev=p+a
                    arrivals=tuple(arrivals)
                    for t in tab:
                        for end,rates,v in trace(t,arrivals):
                            assert len(end)+len(early)==int(name[0]) and total([*end,*(a for a,r in early)])==zero
                            assert not any(x==neg(y)for x in end for y in end)
                            checks[name]+=1
                            move(out[name,p,early,end],shape(low,rates),w*v*h**(n-1),U,V)
    return {k:trim(v)for k,v in out.items()if any(v.values())},checks
if __name__=='__main__':
    a,b=raw()
    print(len(pool),b,len(a),sum(map(len,a.values())))
    print(Counter(t[0]for t in a),trace.cache_info())
    print(tuple(max(abs(k[j])for x in a.values()for k in x)for j in range(3)))
