"""Orientation-dependent final pairs in the original 12-triangle fourth moment."""
import sys
from pathlib import Path
from functools import lru_cache
from math import comb
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root),str(root/'goal03r3/orthogonal/powerloss')]
import price_b as original
from price_b import noise,dirichlet,mass,P,H,radii,W,iv,R,F
import pair
from goal03r4_next.b_lower.refusal import gate
s=iv.sqrt
J=(0,1,2)
classify=tuple(frozenset(set(J)-{i}) for i in J)+tuple(frozenset({i}) for i in J)
@lru_cache(None)
def weight(i,j,share):
    x,y=classify[i],classify[j]
    # -2 same triangle, -1 disjoint, otherwise only index share is common.
    reps=x&y if share==-2 else x&y&{share}
    keys=x|y
    if share==-2 and len(keys)>1:
        def joint(j,k):
            off=3-j-k
            return (dirichlet.bound(off)*mass.q[j]*mass.q[k]).b
        price=min(max(joint(j,k) for k in keys if j!=k) for j in keys)
    else:price=min(pair.M[pair.I[j]].b for j in keys)
    assert 0<price<1
    return 2**len(reps)*price
def display(*args):
    print(*[float(x.b) if hasattr(x,'_mpi_') else x for x in args],flush=True)
@lru_cache(None)
def share(i):return 1/R(mass.n[i])-1/R(12)
@lru_cache(None)
def interference(i):
    a=1+pair.beta/(2*mass.q[i])
    M=pair.M[pair.I[i]]
    return s((a*a*M-a).b*8)/a.a
def components(g,sgn=None):
    X,Y=g[:3],g[3:]
    diag=off=variance=R(0)
    for i in range(6):
        for j in range(6):
            a=g[i]*g[j]
            b=a*weight(i,j,-2)/48
            diag+=b
            # 2a²+4ab+5b²+48 v'M²v. The last term is expanded below.
            variance+=b*(5 if min(i,j)>=3 else 2)
            off+=a*(7*weight(i,j,-1)/48+sum(share(k)*weight(i,j,k)/4 for k in J))
    trace=diag+off
    matrix=diag
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        # M is the symmetric matrix in the real independent innovation basis.
        variance+=(X[j]*Y[k]*weight(k+3,j,-2)+X[k]*Y[j]*weight(j+3,k,-2))/8
        if sgn is None or sgn[j]==sgn[k]:
            variance+=2*s(X[j]*X[k]*Y[j]*Y[k])*weight(i,i+3,-2)/8
        t=X[i]
        m=min(pair.M[pair.I[z]].b for z in (j,k))
        phase=(m+min(interference(j).b,interference(k).b,m))/2
        a=2*t*t*phase+2*t*(Y[j]+Y[k])*m
        a+=sum(Y[r]*Y[u]*weight(r+3,u+3,i) for r in (j,k) for u in (j,k))
        b=R(0)
        # The linear part of the shared conditional second has a common X_i.
        for p,r in ((j,k),(k,j)):
            b+=X[p]*Y[r]*weight(p,p,-1)
        if sgn is None or sgn[j]==sgn[k]:
            b+=2*s(X[j]*X[k]*Y[j]*Y[k])*weight(j,k,-1)
        variance+=share(i)*(a+2*b)/4
        matrix+=share(i)*t*t*phase/4
    return trace,variance,matrix
def signs(k):
    v=[mass.D(i,k) for i in J]
    assert all(abs(x)>0 for x in v) and all(x>0 for x in mass.c)
    return tuple(1 if x>0 else -1 for x in v)
def data(r):
    weights=[comb(4,k)*r**(4-k) for k in range(1,5)]
    g=[mass.rows(k) for k in range(1,5)]
    V=[sum(a*x for a,x in zip(weights,row)) for row in zip(*g)]
    return weights,g,V
def fourth(r,d,verbose=False):
    w,g,V=data(r)
    agg=sum(w)
    A=1+(1/d-1)/agg
    B=((1-d)*(agg-1)+1/d-1)/agg**2
    for i in range(6):
        for j in range(6):
            assert A*sum(a*x[i]*x[j] for a,x in zip(w,g))-B*V[i]*V[j]>0
    total=A*sum(a*sum(components(x,signs(k))[:2]) for k,(a,x) in enumerate(zip(w,g),1))-B*components(V)[0]
    if verbose:display('r,d,fourth',r,d,total)
    return total.b
def matrix(r,a,b,verbose=False):
    weights,g,V=data(r)
    def lift(i):
        t=b*V[i]
        return t+sum(c*mass.plus(x[i],t*a) for c,x in zip(weights,g))
    G=[lift(i) for i in J]+[x/(2*(1-a)) for x in V[3:]]
    out=s(components(G)[2])
    if verbose:display('r,a,b,matrix',r,a,b,out)
    return out.b
if __name__=='__main__':
    assert __debug__
    for k in range(1,5):
        g=mass.rows(k)
        display('signs',k,signs(k),*g)
        display('previous',*mass.components(g))
        display('oriented sums',*components(g,signs(k)))
    r=R('.37')
    for d in ('.30','.35','.4','.42','.5','.57','.6'):
        fourth(r,R(d),True)
    for a in ('.65','.75','.82','.85','.88','.92'):
        for t in ('.15','.25','.31','.38'):matrix(r,R(a),R(t),True)
    W.M.rebase.guard()
