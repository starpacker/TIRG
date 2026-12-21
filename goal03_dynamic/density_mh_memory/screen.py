"""Bare OU static-response diagnostic, not a genuine accepted-path bound."""
import sys,json,math
from collections import Counter
from pathlib import Path
from itertools import product
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_mh_orbit'))
from orbit import K,O,dot,add,neg,modes,tau,a,root,fmt
from functools import lru_cache
def screen():
    one=D(1)
    Q={k:D(v) for k,v in modes.items()}
    A=a[:2]+((1,2,0),)
    B=a
    @lru_cache(maxsize=None)
    def time(k):return (1-(-D('.056')*k).exp())/k
    sym=Counter()
    for p,q in product(K,repeat=2):
        k=neg(add(p,q))
        if k not in Q:continue
        sym[tuple(sorted((k,p,q)))]+=-D('.18')*dot(p,q)*Q[k]*time(Q[k]+Q[p]+Q[q])
    sym[(O,)]=(123-D(tau.numerator)/D(tau.denominator))/50*time(Q[O])
    def norm2(P):
        u=D()
        for w,x in P.items():
            t=x*x
            for i,k in enumerate(w):
                t*=1+w[:i].count(k)
                t/=Q[k]
            u+=t
        return u
    def polys(k):
        force=Counter();grad=Counter()
        for p in K:
            q=add(k,neg(p))
            if q in Q:force[tuple(sorted((p,q)))]+=-D('.18')*dot(p,q)
        for w,x in sym.items():
            if neg(k) not in w:continue
            t=list(w);t.remove(neg(k))
            grad[tuple(t)]+=w.count(neg(k))*x
        circ=Counter(force);circ.subtract(grad)
        return force,grad,circ
    def multiply(P,R):
        # Left factor is quadratic. Contract zero, one or two cross-pairs.
        u=Counter()
        for (i,j),x in P.items():
            if not x:continue
            for w,y in R.items():
                if not y:continue
                t=x*y
                u[tuple(sorted((i,j)+w))]+=t
                for a,k in enumerate(w):
                    m=w[:a]+w[a+1:]
                    if k==neg(i):
                        u[tuple(sorted((j,)+m))]+=t/Q[i]
                        for b,l in enumerate(m):
                            if l==neg(j):u[m[:b]+m[b+1:]]+=t/(Q[i]*Q[j])
                    if k==neg(j):u[tuple(sorted((i,)+m))]+=t/Q[j]
        return u
    def prodnorm(P,R):return norm2(multiply(P,R))
    def conj(P):return {tuple(sorted(map(neg,w))):x for w,x in P.items()}
    def show(x):return str(x.quantize(D('1e-16')))
    ans=dict(calibration_only=True,phi2=show(norm2(sym)))
    for name,S in [('A',A),('B',B)]:
        P=[polys(k)for k in S]
        T=D('.008')
        V2=2*sum(norm2(v)for f,g,v in P)
        F2=2*sum(norm2(f)for f,g,v in P)
        G2=2*sum(norm2(g)for f,g,v in P)
        VP2=2*sum(prodnorm(v,sym)for f,g,v in P)
        VG2=4*sum(prodnorm(v,r)for f,g,v in P for h,r,w in P)
        VF2=4*sum(prodnorm(v,h)for f,g,v in P for h,r,w in P)
        v4=4*sum(prodnorm(v,w)for f,g,v in P for _,_,w in P)
        scalar=Counter()
        for f,g,v in P:
            term=multiply(v,conj(g))
            scalar.update(term);scalar.update(conj(term))
        VGdot=norm2(scalar)
        assert VGdot<=VG2
        # a=sqrt(T/2)(g-v), b=sqrt(T/2)(g+v); H is the antisymmetric difference.
        wa=2*T*VP2+2*T*T*VG2
        wb=2*T*V2
        evenQ=2*T*VP2+T*T*(VG2+VGdot)
        r2=2*T*V2
        hs=2*T*v4.sqrt()
        assert abs(wa-evenQ-T*T*(VG2-VGdot))<D('1e-45')
        rows=dict(force2=F2,grad2=G2,current2=V2,phi_current=VP2,grad_current=VG2,force_current=VF2,
                  gdotv2=VGdot,leading_A_KL=wa,leading_B_KL=wb,current4=v4,q2=evenQ,h2=r2,h4sqrt=hs)
        ans[name]={k:show(x)for k,x in rows.items()}
    return ans
if __name__=='__main__':
    with localcontext()as ctx:
        ctx.prec=64
        data=screen()
    print(json.dumps(data,indent=1))
    out=here/'screen.json'
    if '--write'in sys.argv:
        with out.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(out.read_bytes())==data
