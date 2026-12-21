"""Independent rational test of the two time integrations with noncommuting drifts."""
from collections import Counter
from fractions import Fraction as R
from functools import cache

x={(1,0):R(1)}
y={(0,1):R(1)}
def add(*items):
    result=Counter()
    for a,p in items:
        for k,v in p.items():result[k]+=a*v
    return {k:v for k,v in result.items()if v}
def mul(P,Q):
    result=Counter()
    for (i,j),a in P.items():
        for (k,l),b in Q.items():result[i+k,j+l]+=a*b
    return result
def diff(P,r):
    return {(i-(r==0),j-(r==1)):a*(i,j)[r] for (i,j),a in P.items()if (i,j)[r]}
def drift(P,u,v):
    return add((1,mul(u,diff(P,0))),(1,mul(v,diff(P,1))))
def Q(P):
    return add((1,diff(diff(P,0),0)),(1,diff(diff(P,1),1)),(-2,mul(x,diff(P,0))),(-3,mul(y,diff(P,1))))
def D(P):return drift(P,add((-1,x),(2,y)),add((1,x),(-1,y)))
def L(P):return add((1,Q(P)),(1,D(P)))
@cache
def m(i,j):
    if min(i,j)<0:return R()
    if i:return R(3*(i-1),7)*m(i-2,j)+R(j,7)*m(i-1,j-1)
    if j:return R(2*(j-1),7)*m(i,j-2)
    return R(1)
def avg(P):return sum(v*m(i,j)for (i,j),v in P.items())
def pair(P,Q):return avg(mul(P,Q))
def act(g,b,J):
    return pair(g,L(J))+b*pair(g,J)
def byparts(g,b,J):
    return pair(add((2*b,g),(-1,D(g))),J)-2*sum(pair(diff(g,r),diff(J,r))for r in (0,1))
def seq(A,F,n):
    out=[F]
    for j in range(n):out.append(A(out[-1]))
    return out
def check(n=14):
    # L has drift (-3x+2y,x-4y), invariant covariance [[3,1],[1,2]]/7.
    for i in range(7):
        for j in range(7-i):assert avg(L({(i,j):R(1)}))==0
    f=x;g={(0,3):R(1),(0,1):R(-1)}
    a,b=2,9
    assert not add((1,Q(f)),(a,f)) and not add((1,Q(g)),(b,g))
    F,G=D(f),D(g)
    K=[R((-a)**i-(-b)**i,b-a) for i in range(n+1)]
    J=pair(g,L(f));assert J and J==-pair(f,L(g))
    assert J==(b*pair(g,F)-a*pair(f,G))/(a+b)
    A,B=seq(L,f,n),seq(L,g,n)
    H=[pair(g,p)-pair(f,q)for p,q in zip(A,B)]
    R1=seq(Q,F,n);R2=seq(Q,G,n)
    static=[];mix={}
    for j,(u,v)in enumerate(zip(R1,R2)):
        v0=act(g,b,u)-act(f,a,v)
        assert v0==byparts(g,b,u)-byparts(f,a,v)
        static.append(v0)
        for k,(z,w)in enumerate(zip(seq(L,D(u),n-j),seq(L,D(v),n-j))):
            mix[j,k]=act(g,b,z)-act(f,a,w)
    assert any(static) and any(mix.values()) and mix[1,0]!=mix[0,1]
    for i in range(n+1):
        estimate=2*J*K[i]+sum(K[i-1-j]*static[j]for j in range(i-1))
        estimate+=sum(K[i-2-j-k]*mix[j,k] for j in range(i-2)for k in range(i-2-j))
        assert H[i]==estimate
    print('exact identities through order',n,'J',J,'ordered terms',mix[1,0],mix[0,1])
if __name__=='__main__':check()
