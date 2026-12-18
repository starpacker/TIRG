"""Deterministic algebraic controls. No lattice proposal and no trajectories."""
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import product,permutations,combinations
from math import factorial,prod,gcd
from functools import reduce
import numpy as np
J=(0,1,2)
def index(v):
    t=reduce(gcd,v)
    assert t==1
    return min(v,tuple(-a for a in v))
def orbit():
    tri={tuple(index(tuple(k[i]*e for i,e in zip(p,s))) for k in ((1,0,0),(1,1,0),(-2,-1,0)))
         for p in permutations(J) for s in product((1,-1),repeat=3)}
    assert len(tri)==12
    assert [len(set(t[i] for t in tri)) for i in J]==[3,6,12]
    labels=set().union(*tri)
    assert len(labels)==21
    for x,y in combinations(labels,2):
        assert any(x[i]*y[j]!=x[j]*y[i] for i,j in combinations(J,2))
    a=Counter(tuple(i for i in J if x[i]==y[i]) for x,y in product(tri,repeat=2))
    assert a=={():84,(0,):36,(1,):12,J:12}
    print('unoriented primitive labels, overlap counts',len(labels),sorted(a.items()))
def norm(z):
    return int(z.real)**2+int(z.imag)**2
def term(x,p,b,labels):
    # Integer-complex coefficients. Two times the real part.
    out={}
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        for mon,c in (((labels[i],),p[i]*x[j]*x[k]),((labels[j],labels[k]),b[i]*x[i])):
            out[mon]=c
            out[tuple(-v for v in mon)]=c.conjugate()
    return out
def times(x,y):
    out=defaultdict(complex)
    for a,p in x.items():
        for b,q in y.items():out[tuple(sorted(a+b))]+=p*q
    return out
def wick(q,d):
    # E xi^m bar(xi)^n = m! 1_{m=n}, treating shared variables once.
    out=0j
    for m,a in q.items():
        k=Counter(m)
        if all(k[j]==k[-j] for j in k):
            out+=a*prod(factorial(k[j]) for j in k if j>0)
    assert out.imag==0 and abs(out.real)<2**50
    return F(int(out.real),2**d)
def gaussian():
    x=[1-2j,-1+1j,2-1j]
    cases=0
    for p in product((-1,2),repeat=3):
        b=[-1,-2,-3]
        t=term(x,p,b,(1,2,3))
        z=times(t,t)
        X=list(map(norm,x))
        a=sum(F(p[i]**2*X[i-1]*X[(i+1)%3],2) for i in J)
        d=sum(F(b[i]**2*X[i],2) for i in J)
        r=0
        for i in J:
            j,k=(i+1)%3,(i+2)%3
            r+=X[i]*(b[k]*p[j]*X[k]+b[j]*p[k]*X[j])**2
        assert wick(z,2)==a+d
        assert wick(times(z,z),4)-(a+d)**2==2*a*a+4*a*d+5*d*d+F(3*r,2)
        for i in J:
            j,k=(i+1)%3,(i+2)%3
            y=[2+1j,-1+2j,1j]
            y[i]=x[i]
            labels=[4,5,6]
            labels[i]=i+1
            u=term(y,p,b,labels)
            v=times(u,u)
            def dep(X):return (b[k]**2*norm(X[k])+b[j]**2*norm(X[j]))
            def lin(X):return (p[j]*b[k]*norm(X[k])+p[k]*b[j]*norm(X[j]))
            z0=x[j]*x[k]
            z1=y[j]*y[k]
            G=F(int((z0*z1.conjugate()).real)*p[i]**2,2)
            truth=wick(times(z,v),4)-wick(v,2)*wick(z,2)
            lifted=2*G**2+F(dep(x)*dep(y)+p[i]**2*(norm(z0)*dep(y)+norm(z1)*dep(x)),4)
            lifted+=F(X[i]*lin(x)*lin(y),2)
            assert wick(times(t,u),2)==G and truth==lifted
            cases+=1
    print('integer Gaussian contractions, all signs and shared legs',cases)
def projected():
    # Nonuniform reversible toy P, including negative spectrum.
    w=np.array([[1,6,3,2],[6,1,1,8],[3,1,4,1],[2,8,1,3]],dtype=object)
    d=w.sum(1)
    pi=np.array([F(v,sum(d)) for v in d])
    P=np.array([[F(x,z) for x in row] for row,z in zip(w,d)])
    assert np.array_equal(pi@P,pi)
    assert min(np.linalg.eigvalsh(w.astype(float)))<0
    X=np.array([1,2,0,-1],dtype=object)
    Y=np.array([2,-1,-2,1],dtype=object)
    I=np.eye(4,dtype=object)
    V=X*Y
    def dot(f,g):return sum(pi*f*g)
    def squared(f):return dot(f,f)
    A,B,D=2,3,4
    x,y=F(7,8),F(1,2)
    b=x*y
    U=squared(V)
    Rj=(P-x*I)@X
    Rk=(P-y*I)@Y
    rj=dot(Y*V,Rj)
    rk=dot(X*V,Rk)
    corr=sum(pi[i]*V[i]*P[i,j]*(X[j]-X[i])*(Y[j]-Y[i]) for i,j in product(range(4),repeat=2))
    t=rj+rk-(1-x)*(1-y)*U+corr
    assert t==dot(V,(P-b*I)@V)
    for l in range(1,5):
        W=np.linalg.matrix_power(P,l)
        L=l*(l-1)//2
        v=dot(V,W@V)
        assert abs(v-b**l*U-l*b**(l-1)*t)<=L*squared((P-b*I)@V)
        for Z,T,c,r in ((X,Y,y,rk),(Y,X,x,rj)):
            err=dot(Z*V,W@T)-c**l*U-l*c**(l-1)*r
            assert err**2<=L**2*squared((P-c*I)@T)*squared((P-c*I)@(Z*V))
        true=sum(pi[i]*W[i,j]*(-A*V[i]+B*X[i]*Y[j]+D*Y[i]*X[j])**2 for i,j in product(range(4),repeat=2))
        h=dot(X*X,W@(Y*Y))
        assert true==A*A*U+(B*B+D*D)*h+2*B*D*v-2*A*(B*dot(X*V,W@Y)+D*dot(Y*V,W@X))
        f=X**2-dot(X,X)
        g=Y**2-dot(Y,Y)
        s=sum((x**2)**r*(y**2)**(l-1-r) for r in range(l))
        rem=W-I-s*(P-I)-(x**(2*l)-1-s*(x**2-1))*I
        assert dot(f,rem@g)**2<=L**2*squared((P-x*x*I)@f)*squared((P-y*y*I)@g)
        # Orthogonal splitting of a joint pair by the current field.
        weights=pi[:,None]*W
        U1=X[:,None]*Y[None,:]-Y[:,None]*X[None,:]
        U2=V[:,None]*Y[None,:]-X[:,None]*V[None,:]
        proj=lambda q:np.broadcast_to((W*q.T).sum(1)[None,:],q.shape)
        assert ((U1-proj(U1))*proj(U2)*weights).sum()==0
        assert ((U2-proj(U2))*proj(U1)*weights).sum()==0
    print('reversible expansion, residual bounds, current-field projection at l=1..4: exact')
if __name__=='__main__':
    assert __debug__
    orbit()
    gaussian()
    projected()
