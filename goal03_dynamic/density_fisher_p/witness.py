"""Independent one-pair Hermite examples for grouped vertices and creation rules."""
from collections import defaultdict
from math import factorial as fac,comb
from qblocks import F,fourth,transfer,up
import direction as d
def square(A):
    y=defaultdict(F)
    for a,x in A.items():
        for b,t in A.items():
            for m in range(min(a,b)+1):
                y[a+b-2*m]+=x*t*comb(a,m)*comb(b,m)*fac(m)
    return y
def norm(A,n):return A[n]**2*fac(n) if n>=0 else F()
def test(v):
    # f=sum v_j He_j(W), W,X,Y iid real N(0,1); U=(X+iY)f/sqrt(2)
    # ||OU||^2 = 2|U|^2, O keeps only +/- one vector.
    u=square(dict(enumerate(map(F,v))))
    z=square(u)
    B=[[{}]];C=[[{}]];M={}
    r=(0,0,0);k=(1,0,0);V={r:1,k:6}
    for t,a in enumerate(v,1):
        B.append([]);C.append([]);M[t]=[]
        for j in range(t+1):
            a0=F(a*a*(t-j),t*t);a1=F(a*a*j,t*t)
            B[-1].append({r:2*a0,k:a1/3})
            C[-1].append({r:2*a0,k:a1})
            M[t].append({0:a0,1:a1})
    plus,mix=d.pieces(M)
    vector=fourth(B,C,V)
    for n,w in enumerate(vector):
        g=norm(u,n);h=norm(u,n-2)
        assert plus[n]>=2*h and mix[n]>=g+h and w>=4*(g+h)
    m4=2*z[0]
    m8=24*square(z)[0]
    a,b,_,_=d.bound(M)
    assert a>=m4 and b>=m8
    h=transfer(B,C,list(map(up,vector)))
    assert sum(x*x for x in transfer(B,C,h))>=16*m8
    r=transfer(B,C,h+[F()]*(2*len(v)),True)
    assert sum(x*x for x in r)>=16*m8
    # |Z|^4 = 2 + 4(:|Z|^2:) + :|Z|^4:, layer squares 4,16,4.
    for n,x in enumerate(r):
        assert x*x>=16*(4*norm(z,n)+16*norm(z,n-2)+4*norm(z,n-4))
    return m4,m8
if __name__=='__main__':
    assert __debug__
    for v in ([1],[0,1],[0,0,1],[0,0,0,1],[0,1,2,3],[1,2,-1,1]):
        print(v,*test(v))
