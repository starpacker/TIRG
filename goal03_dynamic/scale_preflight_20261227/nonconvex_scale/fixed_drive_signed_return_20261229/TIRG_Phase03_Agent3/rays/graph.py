"""Exact graph tests A(c,b), A(c,a) for R3 through R6.
All computations over Q, u=6 unnormalized cosine inside.
"""
import sympy as sp
from itertools import product
from collections import defaultdict


zero=(0,0)
a,b,c=(1,0),(1,1),(1,2)
neg=lambda p: (-p[0],-p[1])
K=lambda p:9*(p[0]**2+p[1]**2)
half=sp.Rational(1,2)
def setup(R):
    global keep,basis,E,O,n,I
    keep={p for p in product(range(-R,R+1),repeat=2) if K(p)<=9*R*R}
    basis=sorted(k for k in keep if k>=neg(k))
    E=[p for p in basis if p[0]%2==1]
    O=[p for p in basis if p[0]%2==0]
    n=len(O)
    I=sp.eye(n)
def blocks(A):
    left=set(range(A.rows))
    while left:
        bag={min(left)}
        while True:
            nex=bag|{j for j in left if any(A[i,j] for i in bag)}
            if nex==bag:break
            bag=nex
        left-=bag
        yield sorted(bag)
def sylvester(H,A,C):
    X=sp.zeros(H.rows,A.rows)
    for inds in blocks(A):
        Q=A.extract(inds,inds)
        Y=C[:,inds]
        if Y.is_zero_matrix:continue
        for row in blocks(H):
            Z=Y[row,:]
            if Z.is_zero_matrix:continue
            Hj=H.extract(row,row)
            M=sp.kronecker_product(sp.eye(Q.rows),Hj)+sp.kronecker_product(Q.T,sp.eye(Hj.rows))
            sol=M.inv()*Z.vec()
            for col,j in enumerate(inds):
                for ir,r in enumerate(row):X[r,j]=sol[col*len(row)+ir]
    assert H*X+X*A==C
    return X
def cos(k): return {zero:sp.S.One} if k==zero else {k:half,neg(k):half}
def add(*z):
    y=defaultdict(int)
    for f in z:
        for k,v in f.items(): y[k]+=v
    return {k:v for k,v in y.items() if v!=0}
def scale(r,f):return {k:r*v for k,v in f.items() if r*v!=0}
def mul(f,g,fac=None):
    y=defaultdict(int)
    for (i,j),v in f.items():
        for (l,m),w in g.items():
            y[i+l,j+m]+=v*w*(1 if fac is None else fac((i,j),(l,m)))
    return add(y)
def pair(f,g):return sum(v*g.get(neg(k),0) for k,v in f.items())
def P(f):return {k:v for k,v in f.items() if k in keep}
def vec(f,B):return sp.Matrix([(1 if p==zero else 2)*f.get(p,0) for p in B])
def field(v,B):return add(*(scale(x,cos(k)) for x,k in zip(v,B)))
def hess(x,B):
    xx=mul(x,x)
    return sp.Matrix.hstack(*(3*vec(mul(xx,cos(p)),B) for p in B))
def mon(x,y):return 3*hess_linear(x,y)
def hess_linear(x,y):
    xy=mul(x,y)
    return sp.Matrix.hstack(*(vec(mul(xy,cos(p)),O) for p in O))
def inv(m,v):
    return m.inv()*v
def run(base,other,source):
    x,y=cos(base),cos(other)
    def kernel(p,q):
        J=-K(p)-K(q)
        beta=-9*(p[0]*q[0]+p[1]*q[1])
        return {'J':J,'lambda':-J-beta,'beta':beta,'constant':1,'Jplus':J+1}[source]
    def B(f,g):return P(mul(f,g,kernel))
    # Build the transpose by actual inner products, never equate a
    # Fourier coefficient transpose to its Euclidean adjoint at zero.
    def adj(f,g):return sp.Matrix([(1 if p==zero else 2)*2*pair(B(f,cos(p)),g) for p in O])
    G0=P(mul(mul(x,x),x))
    alpha=sp.Rational(3,4)
    assert G0==scale(alpha,x)
    H=hess(x,O); A=hess(x,E)
    assert A==A.T
    b0=vec(B(x,x),O)
    d0=inv(H+2*alpha*I,H*b0+adj(x,G0))
    from functools import lru_cache
    def jets(y):return cached(tuple(sorted(y.items())))
    @lru_cache(None)
    def cached(items):
        y=dict(items)
        h1=2*mon(x,y);h2=mon(y,y)
        g1=scale(3,P(mul(mul(x,x),y)))
        g2=scale(3,P(mul(mul(x,y),y)))
        b1=2*vec(B(x,y),O);b2=vec(B(y,y),O)
        r1=H*b1+h1*b0+adj(x,g1)+adj(y,G0)
        r2=H*b2+h1*b1+h2*b0+adj(x,g2)+adj(y,g1)
        return h1,h2,vec(g2,E),r1,r2
    def rhs1(p):
        h1,h2,g2,r1,r2=jets(cos(p))
        return r1-h1*d0
    L=sylvester(H+alpha*I,A,sp.Matrix.hstack(*(rhs1(p) for p in E)))
    assert L*vec(x,E)==2*d0
    # Hidden graph for the original A.
    ha=[p for p in E if p not in (a,b,c)]
    Ha=hess(x,ha)
    y=add(y,field(inv(Ha,-3*vec(mul(mul(x,x),y),ha)),ha))
    y2=field(inv(Ha,-3*vec(mul(mul(x,y),y),ha)),ha)
    assert vec(mul(mul(x,x),y),ha).is_zero_matrix
    assert vec(add(mul(mul(x,x),y2),mul(mul(x,y),y)),ha).is_zero_matrix
    def rhs2(z):
        h1,h2,g2,r1,r2=jets(z)
        return r2-h1*L*vec(z,E)-h2*d0-L*g2
    idx=[i for ids in blocks(A) if any(E[j] in y for j in ids) for i in ids]
    B1=A.extract(idx,idx)
    k=len(idx)
    eq=sp.kronecker_product(sp.eye(k),B1)+sp.kronecker_product(B1,sp.eye(k))
    def half2(i,j):
        u,v=cos(E[i]),cos(E[j])
        return (rhs2(add(u,v))-rhs2(u)-rhs2(v))/2
    C=sp.Matrix.hstack(*(half2(i,j) for i in idx for j in idx))
    T=sylvester(H,eq,C)
    yy=vec(y,E)[idx,:]
    d2=T*sp.kronecker_product(yy,yy)
    h1,h2,g2,r1,r2=jets(y)
    d1=L*vec(y,E)
    assert (H+alpha*I)*d1+L*A*vec(y,E)+h1*d0==r1
    if source in ('lambda','constant'):
        assert d0==b0 and d1==2*vec(B(x,y),O) and d2==vec(B(y,y),O)
    h2=h2+2*mon(x,y2)
    d2+=L*vec(y2,E)
    z0=inv(H,d0);z1=inv(H,d1-h1*z0);z2=inv(H,d2-h1*z1-h2*z0)
    w0,w1,w2=[field(d,O) for d in (z0,z1,z2)]
    # W=Q+1/2 <d,H^-1 d>. Hidden-even gradient vanishes on pure c.
    d=field(d0,O)
    def d_source(p):
        v=cos(p)
        return 2*(2*pair(B(x,v),d)+pair(add(B(x,x),scale(-2,d)),field(L*vec(v,E),O)))
    gradQ=inv(A+alpha*sp.eye(len(E)),-sp.Matrix([d_source(p) for p in E]))
    for p in ha:
        v=cos(p)
        assert gradQ[E.index(p)]==0
        assert pair(field(L*vec(v,E),O),w0)==3*pair(mul(x,v),mul(w0,w0))
    obs=2*pair(x,add(B(x,w2),B(y,w1),B(y2,w0)))
    corr=3*(pair(mul(x,x),add(mul(w1,w1),scale(2,mul(w0,w2))))+2*pair(mul(x,y),mul(w0,w1))+pair(mul(x,y2),mul(w0,w0)))
    if source in ('lambda','constant'): assert obs==corr
    if other==a:return 12*(obs-corr),None,None
    # Original B after permutation of axes, including hidden graph derivatives.
    e=(0,1)
    hid=[p for p in basis if p not in (b,c,e)]
    Hh=hess(x,hid)
    def tangent(v):
        q=cos(v)
        adjv=field(inv(Hh,-3*vec(mul(mul(x,x),q),hid)),hid)
        k=add(q,adjv)
        assert vec(mul(mul(x,x),k),hid).is_zero_matrix
        return k
    k=tangent(other); ke=tangent(e)
    k2=field(inv(Hh,-6*vec(mul(mul(x,k),ke),hid)),hid)
    assert (3*vec(mul(mul(x,x),k2),hid)+6*vec(mul(mul(x,k),ke),hid)).is_zero_matrix
    dk=field(L*vec(k,E),O)
    stat=pair(dk,ke)+pair(field(d0,O),k2)
    flow=pair(add(scale(2,B(x,k)),scale(-1,dk)),cos(e))
    return 12*(obs-corr),stat,flow
def main():
    checks=[sp.Rational(54216,25),sp.Rational(182622087,19600),-sp.Rational(733805649,13175),-sp.Rational(226760023287,3822025)]
    for R in range(3,7):
        setup(R)
        rows=[]
        for y in (b,a):
            out={t:run(c,y,t) for t in ('beta','J','lambda','Jplus')}
            print(R,c,y,out,flush=True)
            beta,J,L=[out[t][0] for t in ('beta','J','lambda')]
            assert out['Jplus'][0]==J and L==0
            if y==b:
                assert beta==checks[R-3]
                assert out['J'][2]!=0 and out['lambda'][2]==0 and out['lambda'][1]!=0
            rows.append([J,beta-J])
        M=sp.Matrix(rows)
        print('A',R,M,'det',M.det(),flush=True)
        assert M.det()!=0
    print("graph rank PASS")
if __name__=="__main__":main()
