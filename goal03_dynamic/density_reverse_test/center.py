"""Exact norm of (passive D)_i g by the directional Wick generating function."""
from pathlib import Path
import sys,json
from functools import cache
from math import prod,comb,factorial
from fractions import Fraction as F
from collections import Counter,defaultdict
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_adjoint4'))
import certificate as ce
from certificate import c
def norm2():
    g={bytes.fromhex(x):round(v*ce.T)for x,y,v in ce.read('density_adjoint4/g')}
    assert len(g)==848 and g[b'']==ce.T
    G={u:v for x,v in g.items()for u in ce.orbit(x)}
    words={b''}
    for H in g:
        for m in range(1<<len(H)):
            words.add(c.canon(bytes(i for t,i in enumerate(H)if (m>>t)&1)))
    V=c.L
    W=[(500*V)//u for u in c.q]
    assert all(x*u==500*V for x,u in zip(W,c.q))
    rates=(9,45,18)
    labels=[[c.w[i] for i,t in enumerate(c.q)if t==1487+4500*k//9]for k in rates]
    coeff=[F(),c.S.lin,F('-.412'),-F(1,6)]
    den=24*ce.T
    @cache
    def partial(t,d):
        if d==4:
            assert t==0
            return [(h,0)for h in G if len(h)==4]
        return c.replacement(t,d)
    @cache
    def selections(h):
        out=Counter()
        for j in range(1<<len(h)):
            v=j.bit_count()
            u=len(h)-v
            if max(u,v)<=3:out[u,v,sum(c.w[i]for b,i in enumerate(h)if j>>b&1)]+=1
        return out
    steps=[Counter({0:1})]
    for r in range(3):
        y=Counter()
        for t,v in steps[-1].items():
            for b,f in zip(c.w,W):y[t+b]+=f*v
        steps.append(y)
    @cache
    def ratesum(r,x):return tuple(sum(steps[r][i-x]for i in marks)for marks in labels)
    accum=Counter()
    @cache
    def matched(u,v):return [(r,u+r,v+r) for r in range(max(0,1-u,1-v),4-max(u,v))]
    for I in sorted(words,key=len):
        t=-sum(c.w[i]for i in I)
        tab=defaultdict(Counter)
        for d in range(5-len(I)):
            for h,m in partial(t,d):
                p=G[bytes(sorted(I+h))]*prod(W[i]for i in h)*(24//c.mul(h))
                for (u,v,k),count in selections(h).items():tab[u,v][k]+=count*p
        wt=c.orbit(I)*prod(W[i]for i in I)*(24//c.mul(I))
        for (u,v),left in tab.items():
            for (w,z),right in tab.items():
                for r,A,B in matched(u+w,v+z):
                    if not r:
                        sums=[sum(x*right.get(k-i,0) for k,x in left.items()for i in grp)for grp in labels]
                    else:
                        sums=[0,0,0]
                        for k,x in left.items():
                            for l,y in right.items():
                                m=x*y
                                for j,h in enumerate(ratesum(r,k-l)):
                                    sums[j]+=m*h
                    for j,x in enumerate(sums):
                        accum[j,r,A,B,len(I)]+=x*wt
    val=[F()]*3
    baseline=[F()]*3
    for (j,r,A,B,l),x in accum.items():
        v=F(x*factorial(A)*factorial(B),factorial(r)*24*den**2*V**(l+A+B-r)*len(labels[j]))
        val[j]+=v*coeff[A]*coeff[B]
        if l==0 and A==B==r:baseline[j]+=v*coeff[A]*coeff[B]
    for j,gr in enumerate(labels):
        check=sum(F(steps[r][gr[0]]*factorial(r),V**r)*coeff[r]**2 for r in range(1,4))
        assert check==baseline[j]
    return dict(count=len(words),squares={str(i):str(v)for i,v in zip(rates,val)})
if __name__=='__main__':
    x=norm2()
    print(x['count'],[float(F(v))for v in x['squares'].values()])
    if '--store' in sys.argv:
        with (here/'center.json').open('x',encoding='ascii')as stream:json.dump(x,stream,indent=1);stream.write('\n')
    else:assert x==ce.read('density_reverse_test/center')
