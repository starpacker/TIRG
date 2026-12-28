"""Independent Wick contraction check of closed one-triad bilinear formula."""
from functools import lru_cache
from collections import defaultdict
from fractions import Fraction as F
from low_triad_kernel import Iv,h,exp_iv,I1,I2,kernel
import json
from pathlib import Path
neg=lambda p:tuple(-x for x in p)
sub=lambda p,q:tuple(a-b for a,b in zip(p,q))
K=lambda p:9*sum(x*x for x in p)
b=(1,1,0);c=(1,2,0)
def check(m,e):
    modes=tuple(sorted({b,c,e,neg(b),neg(c),neg(e)}));WSS=set(modes)
    q=lambda p:F(K(p))+m
    lam=lambda I:sum(map(q,I),F(0))
    wr=lambda x:tuple(sorted(x))
    @lru_cache(None)
    def wickprod(A,B):
        if not A:return ((B,F(1)),)
        p=A[0];out=defaultdict(F)
        for w,v in wickprod(A[1:],B):out[wr((p,)+w)]+=v
        for i,s in enumerate(B):
            if s==neg(p):
                for w,v in wickprod(A[1:],B[:i]+B[i+1:]):out[w]+=v/q(p)
        return tuple((w,v)for w,v in out.items()if v)
    kb,kc,ke=K(b),K(c),K(e)
    Q=q(b)+q(c)+q(e)
    kbar=(q(b)*kb+q(c)*kc+q(e)*ke)/Q
    def evaluate(current,gradient):
        @lru_cache(None)
        def Bmon(I):
            out=defaultdict(F)
            for i,p in enumerate(I):
                for j in modes:
                    k=sub(p,j)
                    if k not in WSS:continue
                    coeff=current*(kbar-K(p))+gradient*3
                    for w,x in wickprod(I[:i]+I[i+1:],wr((j,k))):out[w]+=coeff*x
            return tuple((w,x)for w,x in out.items()if x)
        @lru_cache(None)
        def mu1(I):
            return dict(Bmon(I)).get((),F(0))/lam(I) if I else F(0)
        @lru_cache(None)
        def mu2(I):
            return sum((a*mu1(w)for w,a in Bmon(I)),F(0))/lam(I) if I else F(0)
        def cv(I,J,mu):return sum((a*mu(w)for w,a in wickprod(I,J)),F(0))
        def cv0(I,J):return dict(wickprod(I,J)).get((),F(0))
        f,g=wr((b,neg(b))),wr((c,neg(c)))
        stat=(exp_iv(lam(g))-exp_iv(lam(f)))*cv(f,g,mu2)
        def first(f,g):return sum((I1(lam(g),lam(w))*(a*cv(f,w,mu1))for w,a in Bmon(g)if cv(f,w,mu1)),Iv(0))
        def second(f,g):
            return sum((I2(lam(g),lam(u),lam(w))*(a*z*cv0(f,w))for u,a in Bmon(g)for w,z in Bmon(u)if cv0(f,w)),Iv(0))
        return [stat,first(f,g)-first(g,f),second(f,g)-second(g,f)]
    a=evaluate(1,1);v=evaluate(1,0);s=evaluate(0,1)
    mixed=[x-y-z for x,y,z in zip(a,v,s)]
    closed=kernel(m,ke)
    out={}
    for key,x in zip(('stat','first','second'),mixed):
        y=closed[key]
        assert max(x.l,y.l)<=min(x.n,y.n),(m,e,key)
        out[key]={'wick':x.json(),'closed':y.json()}
    return out
if __name__=='__main__':
    out={}
    for m in [F(1487,500),F(29078145815721927,10000000000000000)]:
        out[str(m)]={str(e):check(m,e)for e in [(0,1,0),(2,3,0)]}
    Path(__file__).with_name('WICK_CROSSCHECK.json').write_text(json.dumps(out,indent=2)+'\n')
    print('12 separate exact interval checks PASS')
