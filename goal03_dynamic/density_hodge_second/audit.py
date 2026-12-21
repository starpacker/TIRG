"""Cardinality, tensor conventions, and an exact scalar-chaos test."""
from forms import *
import four
from functools import cache
from math import fsum
def count():
    # Coefficient of z^0 in the complete homogeneous symmetric polynomial of X
    @cache
    def h(d,p):
        if d==0:return int(p==hd.O)
        if sum(x*x for x in p)>9*d*d:return 0
        if d==1:return int(p in hd.K)
        t=0
        for j in range(1,d+1):
            for k in vectors:
                m=tuple(sorted(abs(v-j*b)for v,b in zip(p,k)))
                t+=h(d-j,m)
        assert t%d==0
        return t//d
    return {str(i):h(i,hd.O)for i in range(1,6)}
def heprod(U,V):
    out=Counter()
    for i,x in U.items():
        for j,y in V.items():
            for l in range(min(i,j)+1):
                out[i+j-2*l]+=x*y*comb(i,l)*comb(j,l)*fac(l)
    return out
def scalar():
    # All slots aligned. The graph norm is attained for positive coefficients.
    U={d:F(1,(d+1)**3) for d in range(5)}
    B=[[{0:x*x}for j in range(d+1)]for d,x in U.items()]
    H=heprod(U,U)
    w=four.fourth(B,{0:1})
    for n,a in enumerate(w):assert 0<=a-H[n]**2*fac(n)<F('1e-14')
    for i in range(2):
        H=heprod(H,U)
        v=four.transfer(B,[ur(t)for t in w])
        w=[x*x for x in v]
        for n,a in enumerate(w):assert 0<=a-H[n]**2*fac(n)<F('1e-13')
def gauges():
    # Derivative of the actual ordered drift generates the same linear H.
    def k0(a,k):
        r=hd.sub(k,a)
        def diff(u,v,o):return F(hd.K[u]+hd.K[v]-hd.K[o],50)-hd.b
        return (diff(a,r,k)-diff(neg(k),r,neg(a)))/(hd.q[k]+hd.q[a]+hd.q[r])
    count=0
    for a,k in product(vectors,repeat=2):
        if hd.sub(k,a) in hd.K:
            assert k0(a,k)==hd.h(a,k)
            count+=1
    assert count==7009
    # Recover xi by the Gaussian adjoint, including repeated labels.
    passed=0
    for i,(W,_) in enumerate(reps()):
        if len(W)>3 and i%113:continue
        for z in set(W):
            k=neg(z)
            L=list(W);L.remove(z)
            y=P(k,L)
            if L:
                for j,a in enumerate(L):
                    H=L[:j]+L[j+1:]
                    t=K(a,k,H)
                    assert t==-K(z,neg(a),H)
                    y+=hd.q[a]*t/len(L)
            assert y==hd.kernel(k,L)
            passed+=1
    return passed
if __name__=='__main__':
    n=count()
    assert n==read('density_hodge_second/bins')['counts']
    print('oriented words',n)
    scalar()
    print('derivative slots',gauges())
