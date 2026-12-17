"""Rational finite reversible chain with a held edge.
Independently check bounded dual transport and the envelope arithmetic."""
from fractions import Fraction as Q
from functional import coefficients,iv,R,rr
def matrix(P,h):return [sum(a*b for a,b in zip(row,h)) for row in P]
def transpose(P):return list(zip(*P))
def dot(a,b):return sum(x*y for x,y in zip(a,b))/len(a)
def sub(a,b):return [x-y for x,y in zip(a,b)]
def verify():
    # Passive symmetric proposal and matched reversible gate. Rejection held.
    T=[[Q(k,10) for k in row] for row in ((6,3,1),(3,5,2),(1,2,7))]
    U=[[Q(k,10) for k in row] for row in ((3,5,2),(1,3,6),(2,5,3))]
    alpha=[[Q(k,10) for k in row] for row in ((10,7,3),(7,10,8),(3,8,10))]
    def gated(M):
        ans=[]
        for i,row in enumerate(M):
            r=[x*y for x,y in zip(row,alpha[i])]
            r[i]+=1-sum(r)
            ans.append(r)
        return ans
    P=gated(T);K=gated(U)
    assert P==[list(c) for c in transpose(P)]
    c=[sum(a*a/b for a,b in zip(row,r)) for row,r in zip(U,T)]
    M=Q(19,10); cap=Q(1,5)
    n=6
    trial=[[1+Q(i*(j-1),78) for j in range(3)] for i in range(n+1)]
    true=trial[0];res=[]
    for i in range(n):
        res.append(sub(matrix(transpose(K),trial[i]),trial[i+1]))
        true=matrix(transpose(K),true)
    d=sub(true,trial[n])
    h=[max(-cap,min(cap,t)) for t in d]
    assert any(abs(t)>cap for t in d)
    q=sum(v*v if abs(v)<=cap else 2*cap*abs(v)-cap**2 for v in d)/3
    assert q==2*dot(h,d)-dot(h,h)
    z=h
    m=dot(h,h)
    s=Q(0);p=Q(0)
    sh=Q(0);A=Q(0);B=Q(0);a=Q(1);b=Q(0)
    tail=cap**2*sum(max(0,1-M/v) for v in c)/3
    for r in reversed(res):
        p+=dot(r,z)
        s+=dot(r,r)
        sh+=dot(z,z)
        A+=a;B+=b
        y=matrix(K,z)
        p2=matrix(P,[t*t for t in z])
        for u,v,w in zip(y,p2,c):
            assert u*u<=min(cap**2,w*v)
            assert u*u<=M*v+cap**2*max(0,1-M/w)
        z=y
        a*=M;b=M*b+tail
        assert dot(z,z)<=a*m+b
    assert p==dot(h,d)
    assert p*p<=s*sh<=s*(A*m+B)
    assert q<=A*s+B/A
    print('rational case, residual, clipped, dual upper',d,q,A*s+B/A)
    # All coefficients, cross-check closed form against explicit summation.
    for k,U,V in coefficients():
        t=iv.exp(R(k)/50000)
        a=R(0);b=R(0)
        for j in range(48):
            a+=t**j;b+=(t**j-1)/(t-1)
        assert a.a<=U.b and U.a<=a.b
        assert ((b*(t-1)+48)-U).a<=0<=((b*(t-1)+48)-U).b
    print('all 469 threshold sums bracketed')
if __name__=='__main__':verify()
