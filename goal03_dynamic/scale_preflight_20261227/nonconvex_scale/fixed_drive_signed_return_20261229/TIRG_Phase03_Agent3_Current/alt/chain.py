"""Consecutive diagonal words, six-window companion check against simultaneous zeros."""
from kinetic import *
from itertools import combinations
@lru_cache(None)
def ymoment(legs,p):
    # p even, single initial product
    def moment(r):
        return prod(factorial(r*n//2) for n in Counter(legs).values())*prod(s[i] for i in legs)**(r//2)
    v=moment(p)
    return root(min(v*rho,v+root(F(9441,100000)*(moment(2*p)-v**2))),p)
@lru_cache(None)
def finalcap(legs,n,l):
    pc=product_cap(legs,n)
    if l==2:return min(pc,ymoment(legs,2)*root(rho))
    if l==1:
        z=43*ymoment(legs,4)*root(rho)+186*root(F(2,10000))*pc
        return min(pc,z/score)
    return pc
@lru_cache(None)
def jump(n,surv):
    ret=defaultdict(F)
    if n>=2:ret[n-2,0,max(0,surv-2)]+=root(123*ff(n,2))*delta
    ret[n-1,1,max(0,surv-1)]+=V0*root(n*q[o])
    for d,V in [(2,t2),(3,t3)]:
        for r in range(min(n,d+1)):
            m=n+d-1-2*r
            ret[m,3-d,max(0,surv-r-1)]+=V[r]*comb(d,r)*root(ff(n,r+1)*ff(m,d-r))
    return [(m,l,k,v) for (m,l,k),v in ret.items() if m>0]
@lru_cache(None)
def diagonal(n,surv,roots):
    if not roots:return F(1)
    lo=n*(F(5,2)+delta)+27
    hi=n*(F(167,2)+delta)-63*surv
    if n==1:lo=hi=q[c]+delta
    # spectral values on exact grid
    return max(abs(prod(w-v for w in roots)) for v in (lo+9*j for j in range(int((hi-lo)/9)+1)))
@lru_cache(None)
def tail(legs,first,w):
    total=[F(0)]*3
    @lru_cache(None)
    def after(n,l,k,offset):
        h=[F(0)]*3
        h[l]=diagonal(n,k,w[offset:])*finalcap(legs,n,l)
        for j in range(offset,len(w)):
            v=diagonal(n,k,w[offset:j])
            for m,r,surv,t in jump(n,k):
                if l+r<=2:
                    for i,y in enumerate(after(m,l+r,surv,j+1)):
                        h[i]+=v*t*y
        return tuple(map(up,h))
    d=sum(q[i]+delta for i in first)
    total[0]=leg_norm(first)*abs(prod(t-d for t in w))*product_cap(legs,len(first))
    for j in range(len(w)):
        diag=abs(prod(t-d for t in w[:j]))
        for (n,l),x in source(first,d).items():
            if not x or not n:continue
            surv=max(0,len(first)-1-(len(first)+2-l-n)//2)
            for i,z in enumerate(after(n,l,surv,j+1)):total[i]+=diag*x*z
    return tuple(map(up,total))
def test(w0,w1):
    assert sorted(w0)==sorted(w1)
    a1=tail((a,b,b),(c,),tuple(w0))
    a2=tail((c,),(a,b,b),tuple(w1))
    print('roots',w0,w1)
    co=[x+y for x,y in zip(a1,a2)]
    print('shell coefficients',*map(float,co))
    # base derivative error from the factored polynomial after scalar recentering
    def rate(h,center):
        cost=sum(x*y for x,y in zip(co,timeprice(4*h)))
        den=1-sum((4*h)**r*abs(sum(prod(v-center for v in sub)
                for sub in combinations(w0,r)))for r in range(1,6))
        assert den>0 and h<=F(1,10000)
        z=h*center
        return (F(5,6)+F(2,5)*z)*h**3*expup(4*z)*cost/den
    for center in (F(sum(w0),5),):
        left=0;right=100000
        while left+1<right:
            mid=(left+right)//2
            if rate(F(mid,10**9),center)<F(1999,1000):left=mid
            else:right=mid
        if w0==(53,110,190,250,92): assert rate(F(69270,10**9),center)<F(1999,1000)
        print('center',center,'h*1e9',left,'cost',float(rate(F(left,10**9),center)))
if __name__=='__main__':
    for w in [(53,229,200,291,79),(53,210,210,210,210),(53,170,180,257,87),(53,150,150,245,110),(53,143,138,231,101),(53,110,190,250,92)]:
        test(w,w)
