"""Read-only exact dual test. No matrix solver or fitted correction is used as evidence."""
from combine import *
from math import isqrt
from functools import lru_cache
def up(x):
    return F(1+isqrt(x*10**60//1),10**30)
P=10**24
def check():
    assert __debug__
    z=json.loads(gzip.decompress((here/'multipliers.json.gz').read_bytes()))
    a={tuple(w):v for w,v in z['static']}
    ell={tuple(w):{int(i):x for i,x in v.items()} for w,v in z['dynamic']}
    assert len(a)==len(z['static']) and len(ell)==len(z['dynamic'])
    norm=0
    for w,by in ell.items():
        assert len(w) in (7,8) and w.count(61)>=len(w)-6 and set(w)==by.keys()
        rep,order=orbit(w)
        m=Counter(w)
        assert w==rep and sum(by[i] for i in w)==0
        factor=prod(q[i] for i in w)/(P*P*order*prod(factorial(k) for k in m.values()))
        norm+=ceil(10**44*factor*sum(by[i]**2*m[i]/q[i] for i in m))
    @lru_cache(None)
    def sym(w):
        rep,g=canonical(w)
        row=ell.get(rep,Counter())
        return {i:sum(row.get(A[i],0) for A in g) for i in set(w)}
    linear=F()
    for n in (8,7):
        raw=exposure.raw_terms(n,n-6)
        for (w,i),(l,u) in ret.raw_terms(n,n-6).items():put(raw,w,i,floor(S*l),ceil(S*u))
        linear+=F(sum(min(sym(w)[i]*x,sym(w)[i]*y) for w,r in raw.items()
                        for i,(x,y) in r.items()),48*P*S)
        del raw
    static=F()
    original=table()
    assert a.keys()=={w for w in original if len(w)>=4}
    for w,x in a.items():
        static+=min(original[w][0]*x,original[w][1]*x)/P
    @lru_cache(None)
    def contraction(tag,v,u):
        x=F()
        for n in (8,7):
            degree=n-len(tag)
            need=max(0,n-6-tag.count(61))
            if degree not in (2,3) or need>degree:continue
            if need==degree:
                if u!=61:continue
                choices=[((61,)*degree,F(-1,6) if degree==3 else F('-.412'))]
            else:choices=split(degree,u,need)
            for b,r in choices:
                w=tuple(sorted(tag+b))
                x+=sym(w)[v]*r
        return x/(48*P)
    deficit=Counter()
    count=Counter()
    for n in (5,6):
        for arg in space(n):
            # All columns, even those not used in the proposal. They may have zero static image.
            count[n]+=1
            i,j,r,M=arg
            stat=sum(x*a[w]/P for w,x in image(*arg).items() if len(w)==n-1)
            dyn=F()
            for t,b,c in ((r,i,j),(i,j,r),(j,r,i)):
                for u,v,sign in ((b,c,-1),(c,b,1)):
                    dyn+=sign*q[t]*contraction(tuple(sorted(M+(t,v))),v,u)
            deficit[n]+=ceil(10**44*(stat-dyn)**2/weight(arg))
    res=up(F(sum(deficit.values()),10**44))
    dual=up(F(norm,10**44))
    return dict(scope='all reachable three-forms, exact degree 4,5 static cancellation, gamma only',
           column_count=count,orbit_rows=len(ell),dual_norm_upper=fmt(dual,-1),
           test_lower=fmt(linear),static_test_lower=fmt(static),
           intercept_lower=fmt((linear+static)/dual),penalty_upper=fmt(res/dual,-1),
           price_by_degree={n:fmt(up(F(k,10**44)),-1) for n,k in deficit.items()})
if __name__=='__main__':
    print(json.dumps(check(),indent=2))
