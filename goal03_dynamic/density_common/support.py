"""Costs for returning to degree <=5, and rigorous undistinguished-slot estimates."""
from centers import *
from itertools import combinations_with_replacement
from math import factorial,isqrt
from collections import Counter
@cache
def size(p,n):
    if n==0:return (int(p==0),int(p==0))
    if n==1:return (int(p in q.ix),int(p in q.ix))
    if n==3 and p not in q.ix:
        # This case is not needed with the tie convention for the output.
        assert False
    v=q.replacement(p,n)
    return len(v),len(set(q.rate(h) for h,m in v))
@cache
def cost(P,r,v,k,c):
    # For each allowed output momentum j, retain r-v suffixes and
    # sum over the v collapsed legs by their total rate.
    ans=0
    for x in (W if k else (0,)):
        p=x-c
        if v==0 and p:continue
        if r==v and P!=p:continue
        if v==1 and p not in q.ix:continue
        if r-v==1 and P-p not in q.ix:continue
        if v==3 and p not in q.ix:continue
        ans+=size(p,v)[1]*size(P-p,r-v)[0]
    return ans
def lowcost(n):
    columns={6:79289,7:133945,8:1840096}[n]
    pairs=[(a,k) for a in range(1,5)for k in range(1+min(4-a,5+a-n)) if n-a+k<=5]
    naive={str((a,k)):columns*len(list(combinations(range(n),a))) for a,k in pairs}
    out=Counter()
    if n>=7:
        for B in set(B for B,t,d,l in src.load_terms(n)):
            r=n-len(B)
            P=-sum(W[i]for i in B)
            for a,k in pairs:
                for v in range(0,min(a,r)+1):
                    for C in combinations(B,a-v):
                        out[str((a,k))]+=cost(P,r,v,k,sum(W[i]for i in C))
        cost.cache_clear()
    return dict(raw=naive,raw_total=sum(naive.values()),by_suffix=out if out else None,
        by_suffix_total=sum(out.values()) if out else None)
rep=sorted(set(q.canon(bytes([i]))[0] for i in range(123)))
rates=tuple(sorted(set(Q)))
E=10**30
@cache
def bins(i,r):
    z=Counter()
    for U,m in q.replacement(W[i],r):
        t=q.rate(U)
        k=F(-1,6) if r==3 else F(t-Q[i]-22087,50000)
        z[t]+=m*k*k*F(500**r,prod(Q[u]for u in U))
    return z
@cache
def term(l,q0,r):
    # q_x times the frequency kernel, with all physical rates q_x=Q_x/500.
    return max(sum(-((-E*v*q0)//(l-q0+t)) for t,v in bins(i,r).items()) for i in rep if Q[i]==q0)
def root(v):
    if not v:return '0'
    return src.s.end(F(1+isqrt(-((-v*E**2)//1)-1),E),True,20)
def ratio(n,r,z):
    need=2 if n>=7 else 1
    mx=F()
    for K in set(combinations(tuple(Q[i]for i in src.ext),need)):
        for tail in combinations_with_replacement(rates[1:],n-need-z):
            H=K+tail+(1487,)*z
            l=sum(H)
            if (l-1487*n)%9000:continue # squared lattice lengths sum to an even integer
            m=n+r-1
            p=F(factorial(m)*n*500*sum(term(l,v,r)for v in H),factorial(n)*E*l)
            if p>mx:mx=p
    return mx
def bound(n):
    data=q.read('density_six/checked') if n==6 else q.read('density_top/prices')[n-7]
    out={}
    for r in (2,3):
        tot=F()
        by={}
        for z in range(3):
            c=ratio(n,r,z)
            u=F(data['by_zero'][str(z)]['Hminus1'])
            tot+=u*u*c
            by[z]=root(c)
        out[n+r-1]=dict(ratio=by,fee=root(tot))
    return out
def run():
    return {n:dict(return_cost=lowcost(n),upper_excluding_old=bound(n))for n in (6,7,8)}
if __name__=='__main__':print(json.dumps(run(),indent=1))
