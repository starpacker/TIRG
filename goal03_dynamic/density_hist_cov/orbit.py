"""Shell-resolved covariance of the Hodge center's visible energy."""
from center import *
from itertools import permutations,product
from collections import Counter
from functools import lru_cache
def rot(k,M):
    z,s=M
    return tuple(k[i]*j for i,j in zip(z,s))
def orbit(k):
    return {rot(k,(z,s)):(z,s)for z in permutations(range(3))for s in product((1,-1),repeat=3)}
def decode(x):
    j=(x+16)%32-16
    y=(x-j)//32
    i=(y+16)%32-16
    assert ((y-i)//32)*1024+32*i+j==x
    return (y-i)//32,i,j
def encode(k):return k[0]*1024+k[1]*32+k[2]
def compact(k):
    raw=bins(p.poly(k),k)
    b={}
    for d,rows in raw.items():
        for r,h in enumerate(rows):
            y=10**36*fac(d)*comb(d,r)
            g={decode(i):int(x*y)for i,x in h.items()}
            assert all(F(g[decode(i)],y)==x for i,x in h.items())
            b[d,r]=(g,y)
    return b
def run():
    keys=[p.a,p.d,p.c]
    data={};base={}
    for k in keys:
        out=compact(k)
        for x,M in orbit(k).items():
            data[x]={q:({encode(rot(i,M)):t for i,t in r.items()},y)
                     for q,(r,y)in out.items()}
        base[k]=p.cov(p.poly(k))
    @lru_cache(None)
    def inner(k,l,i,j,r):
        a,u=data[k][i,r];b,v=data[l][j,r]
        if len(b)<len(a):a,b=b,a
        return F(sum(z*b.get(-h,0)for h,z in a.items()),u*v)
    @lru_cache(None)
    def var(k,l):
        x=F()
        q=p.neg(k);w=p.neg(l)
        for a,b,c,d,e,f in product(range(5),repeat=6):
            if not (b+c+d+e):continue
            i,j,m,n=a+b+c,a+d+e,b+d+f,c+e+f
            if min(i,j,m,n)<1 or max(i,j,m,n)>4:continue
            s=inner(k,q,i,j,a)*inner(l,w,m,n,f)
            t=inner(k,l,i,m,b)*inner(q,w,j,n,e)
            u=inner(k,w,i,n,c)*inner(q,l,j,m,d)
            mult=prod(fac(v)for v in(i,j,m,n))//prod(fac(v)for v in(a,b,c,d,e,f))
            x+=mult*p.sq(min(s,t,u))
        return x
    mean=2*sum(base.values())
    diag={}
    for k,l in product(keys,repeat=2):
        V=4*sum(var(k,y) for y in orbit(l))/len(orbit(l))
        diag[(p.K[k],p.K[l])]=V
    assert all(v==diag[(j,i)]for (i,j),v in diag.items())
    wh=sum(diag.values())
    rms=p.sq(mean+p.sigma*p.sq(wh))
    return dict(shell={str(k):p.fmt(v)for k,v in diag.items()},mean=p.fmt(mean),variance=p.fmt(wh),rms=p.fmt(rms))
if __name__=='__main__':
    out=run();print(json.dumps(out,indent=1))
    f=here/'orbit.json'
    if '--write'in sys.argv:
        with f.open('x',encoding='ascii')as w:json.dump(out,w,indent=2);w.write('\n')
    else:assert out==json.loads(f.read_bytes())
