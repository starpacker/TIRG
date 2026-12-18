"""Independent quartic Wick and gate tail upper checks. Exact rational tensor norms."""
from fractions import Fraction as F
from itertools import product
from collections import Counter,defaultdict
from functools import lru_cache
from math import factorial as fact,comb,prod
from pathlib import Path
from mpmath import iv
import sys
iv.dps=45
R=iv.mpf
root=Path(__file__).resolve().parents[2]
@lru_cache(None)
def entry(k):
    # Symmetrize the h Q X X^3 /12 leg and write the trapezoid term in X and Y.
    w=[1+j for j in k]
    cost=F()
    for idx in range(16):
        noise=[(idx>>j)&1 for j in range(4)]
        x=[1-j for j in noise]
        y=[F(1)-r*F(v,1000) for v,r in zip(w,x)]
        cov=prod(F(1,500) if t else 1/(j+F('1.6')) for t,j in zip(noise,k))
        # X^4-Y^4+2(Y-X)(X^3+Y^3), all in units 1/24
        coef=prod(x)-prod(y)
        for j in range(4):
            coef+=(y[j]-x[j])*sum(prod(v[i] for i in range(4) if i!=j) for v in (x,y))/2
        coef+=F(sum(w),2000)*(prod(x)-prod(y))
        cost+=cov*coef**2/24
    return cost
def tensor():
    P=tuple(q for q in product(range(-3,4),repeat=3) if sum(x*x for x in q)<=9)
    K={q:9*sum(x*x for x in q) for q in P}
    idx={p:min(j,122-j) for j,p in enumerate(P)}
    bits={p:1<<idx[p] if K[p]==45 else int(K[p] in {27,81})<<62 for p in P}
    singles=defaultdict(Counter);pairs=defaultdict(Counter)
    for a,b,c in product(P,repeat=3):
        ab=(a[0]+b[0],a[1]+b[1],a[2]+b[2])
        d=(-ab[0]-c[0],-ab[1]-c[1],-ab[2]-c[2])
        if d not in K or not (bits[a]^bits[b]^bits[c]^bits[d]):continue
        assert a!=tuple(-x for x in b)
        tag=tuple(sorted((K[a],K[b],K[c],K[d])))
        singles[a][tag]+=1
        pairs[ab][tag]+=1
    assert sum(sum(z.values()) for z in singles.values())==393936
    def norms(s):
        return [sum(v*entry(w) for w,v in a.items()) for a in s.values()]
    a=norms(singles);b=norms(pairs)
    total=sum(a)
    assert total==sum(b) and entry.cache_info().currsize==97
    print('direct momentum variance and block ratios',float(total),float(max(a)/total),float(max(b)/total))
    assert max(a)<total*F('.278')**2 and max(b)<total*F('.14')**2
    return total,max(a),max(b)
# Aggregate stars by the count of future vertices with 1,2,3,4 unmatched legs.
@lru_cache(None)
def patterns(j,d,n):
    vals=Counter()
    if not n:return (((),0,1),)
    def rec(k,need,left,ways,c):
        if k==min(j,d):
            if k*left+need>d:return
            w=c+[left]
            count=ways*comb(j,k)**left
            vals[tuple(w),need+k*left]+=count
        else:
            for x in range(left+1):
                if need+k*x>d:break
                rec(k+1,need+k*x,left-x,ways*comb(left,x)*comb(j,k)**x,c+[x])
    rec(0,0,n,1,[])
    return tuple((w,k,m) for (w,k),m in vals.items())
@lru_cache(None)
def value(state):
    if sum(state)==0:return 1
    def use(d):
        rest=list(state);rest[d-1]-=1
        out=0
        for row in product(*(patterns(i+1,d,v) for i,v in enumerate(rest))):
            if sum(k for w,k,m in row)!=d:continue
            targets=[0]*5
            for j,(w,k,m) in enumerate(row,1):
                for r,n in enumerate(w):targets[j-r]+=n
            multiplicity=prod(m for w,k,m in row)*fact(d)
            out+=multiplicity*value(tuple(targets[1:]))*1000**targets[0]
        return out*(0,278,140,278,1000)[d]
    return min(use(j+1) for j,k in enumerate(state) if k)
def wick12():
    x=tensor()
    factor=F(value((0,0,0,12)),1000**12*24**6)
    m=x[0]**6*factor
    print('diagram factor, L12',float(factor),float(m)**(1/12))
    assert m<F('.08076')**12
    sys.path[:0]=[str(root/'goal03r4_next/gauge'),str(root/'goal03r3/weakdual/excess')]
    import wick,chaos
    assert x==wick.norms()
    assert factor==chaos.diagrams(12,(1000,278,140,278,1000))
    print('exact agreement on both tensors and diagram coefficient')
def scalar():
    # Check the same constants on a different interval partition.
    k=R('2.6');q=R('.999935')
    assert k**4>45 and k/6<R('.44')
    assert 1+k*R('.082')**2/2<R('1.01')
    assert k*iv.sqrt(R('.002'))<R('.117')
    a=R('9.65')
    assert 1/iv.exp(1)+a<R('10.03') and -iv.log(1-q)<a
    def price(p):return 16*p*(9+R('4.6')*p)
    whole=price(a)*iv.exp(R('.54'))
    maxcost=(price(a)*iv.exp(R('.3')*R('3.3')**2-R('3.3')**4/24)).b
    t=R('.47')
    for j in range(3300):
        y=R([j,j+1])/1000
        m=y*R('1.01')+R('.0026')*(R('7.5')+R('.44')*y**3)
        H=iv.sqrt(iv.sqrt(m**4+R('1.476')*m*m+3*R('.246')**2))+7*R('.117')
        D=t+R('.44')**2*H**6/4000
        p=(q*iv.exp(-D)).a
        z=p*iv.log(p/q)+(1-p)*iv.log((1-p)/(1-q))
        cost=price(max(z.b,iv.log(10).b))*iv.exp(R('.3')*y*y-y**4/24)
        maxcost=max(maxcost,cost.b)
    lip=16*iv.exp(R('.54'))*R('10.03')*(9+R('9.2')*a)
    b2=R('.0005')*(R('7.5')+R('.44')*R('3.3')**3)**2
    f=R(144)/13
    excess=whole*iv.exp(-R(49)/2)+lip*t*iv.exp(6*b2)*(R('.08076')/t)**f/(f-1)
    print('separate support, all, derivative and excess',*[float(x.b) for x in (maxcost,whole,lip,excess)])
    assert maxcost<2070 and excess<R('.00004')
if __name__=='__main__':
    assert __debug__
    wick12();scalar()
