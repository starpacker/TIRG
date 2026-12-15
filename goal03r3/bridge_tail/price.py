"""One-sided upper tests for the clipped tails of the static F integration."""
from run import N,ranks,radii,nb,base,L
import sys
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from functools import lru_cache
import numpy as np
from scipy.special import ndtri,betaincinv
def merge():
    sha=[]
    raw=[]
    for part in range(nb):
        with np.load(base/'parts'/('part_%02d.npz'%part)) as z:
            assert z['part']==part
            sha.append(str(z['sha']))
            raw.append(z['summary'])
    y=np.vstack(raw)
    assert y.shape==(nb*ranks[-1],2,len(radii))
    assert np.isfinite(y).all() and y.min()>=0
    top=np.sort(y,axis=0)[-1::-1][ranks-1]
    np.savez_compressed(base/'upper.npz',top=top,sha=sha)
    return top
# The alternating series is decreasing at the cutoff. Bound the entire
# truncation by the next term and absorb roundoff at 140 decimal digits.
@lru_cache(maxsize=None)
def qfun(x):
    assert 0<=x<=13
    with localcontext() as c:
        c.prec=140
        z=D(x.numerator)/D(x.denominator)
        a=b=z
        for j in range(1,451):
            a*=-z*z/(2*j)
            b+=a/(2*j+1)
        assert abs(a)<D('1e-110')
        pi=D('3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651')
        value=D('.5')-b/(2*pi).sqrt()
        assert value>D('1e-41')
        return F(value-D('1e-80')),F(value+D('1e-80'))
def certify(n,rank):
    # The floating approximation only proposes a rational normal quantile.
    p=betaincinv(rank,n+1-rank,1-np.exp(-L))
    q=F(int(-ndtri(p)*10**6-.1),10**6)
    with localcontext() as c:
        c.prec=90
        pl=qfun(q)[0]
        a=D(pl.numerator)/D(pl.denominator)
        assert 0<a<D('.001')
        term=(1-a)**n
        total=term
        for j in range(1,rank):
            term*=a*(n-j+1)/((1-a)*j)
            total+=term
        assert total+D('1e-55')<D(-L).exp()
        print(rank,float(q),float(a),float(total))
    return q
def price(top):
    assert N==4194304 and L==16
    assert top.shape==(len(ranks),2,len(radii))
    Q=[certify(N,int(r)) for r in ranks]
    out=[]
    for col,d in enumerate((38,19)):
        points=[]
        finals=[]
        for i,q in enumerate(Q):
            for k,t in enumerate(radii):
                v=F(float(top[i,col,k]))
                a=qfun(q+F(float(t)))[1]
                points.append((v,a))
                if t==8:finals.append((v,v*d*a/(8*(8+q)-d+1)))
        total=last=F(0)
        b=F(1)
        accum={}
        for v,a in sorted(points):
            total+=(v-last)*b
            b=min(b,a)
            accum[v]=total
            last=v
        best=min((accum[v]+p,i,p) for i,(v,p) in enumerate(finals))
        out.append(best[0])
        print('column',col,'upper',float(best[0]),'far-ray rank',ranks[best[1]],'far',float(best[2]))
    print('failure',2*len(ranks)*len(radii)*np.exp(-L))
    return out
if __name__=='__main__':
    if '--merge' in sys.argv:top=merge()
    else:top=np.load(base/'upper.npz')['top']
    price(top)
