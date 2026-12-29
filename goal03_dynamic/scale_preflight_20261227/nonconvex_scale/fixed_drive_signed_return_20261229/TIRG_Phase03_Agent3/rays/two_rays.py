"""Two independent local curl tests in the original R3 A camera.
Exact arithmetic, no trajectory or floating-point limits.
All coordinates are cosine amplitudes until the last conversion by 12.
"""
import sympy as sp
from itertools import product
from collections import defaultdict


zero=(0,0)
a,b,c=(1,0),(1,1),(1,2)
neg=lambda p: (-p[0],-p[1])
K=lambda p:9*(p[0]**2+p[1]**2)
half=sp.Rational(1,2)
keep={p for p in product(range(-3,4),repeat=2) if K(p)<=81}
basis=sorted(k for k in keep if k>=neg(k))
E=[p for p in basis if p[0]%2==1]
O=[p for p in basis if p[0]%2==0]
n=len(O)
I=sp.eye(n)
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
    def jets(y):
        h1=2*mon(x,y);h2=mon(y,y)
        g1=scale(3,P(mul(mul(x,x),y)))
        g2=scale(3,P(mul(mul(x,y),y)))
        b1=2*vec(B(x,y),O);b2=vec(B(y,y),O)
        r1=H*b1+h1*b0+adj(x,g1)+adj(y,G0)
        r2=H*b2+h1*b1+h2*b0+adj(x,g2)+adj(y,g1)
        return h1,h2,vec(g2,E),r1,r2
    eigs=[(q,v) for q,m,vs in A.eigenvects() for v in vs]
    assert len(eigs)==len(E)
    T=sp.Matrix.hstack(*(v for q,v in eigs))
    def linear(q,v):
        h1,h2,g2,r1,r2=jets(field(v,E))
        return inv(H+(alpha+q)*I,r1-h1*d0)
    L=sp.Matrix.hstack(*(linear(q,v) for q,v in eigs))*T.inv()
    assert L*vec(x,E)==2*d0
    def rhs2(z):
        h1,h2,g2,r1,r2=jets(z)
        return r2-h1*L*vec(z,E)-h2*d0-L*g2
    # d2(z) denotes half the Hessian of d applied twice to z.
    coeff=T.inv()*vec(y,E)
    seq=[(q,field(k*v,E)) for k,(q,v) in zip(coeff,eigs) if k!=0]
    d2=sp.zeros(n,1)
    for i,(q,z) in enumerate(seq):
        d2+=inv(H+2*q*I,rhs2(z))
        for p,u in seq[:i]:
            d2+=inv(H+(p+q)*I,rhs2(add(z,u))-rhs2(z)-rhs2(u))
    h1,h2,g2,r1,r2=jets(y)
    d1=L*vec(y,E)
    assert (H+alpha*I)*d1+L*A*vec(y,E)+h1*d0==r1
    if source in ('lambda','constant'):
        assert d0==b0 and d1==2*vec(B(x,y),O) and d2==vec(B(y,y),O)
    z0=inv(H,d0);z1=inv(H,d1-h1*z0);z2=inv(H,d2-h1*z1-h2*z0)
    w0,w1,w2=[field(d,O) for d in (z0,z1,z2)]
    obs=2*pair(x,add(B(x,w2),B(y,w1)))
    corr=3*(pair(mul(x,x),add(mul(w1,w1),scale(2,mul(w0,w2))))+2*pair(mul(x,y),mul(w0,w1)))
    if source in ('lambda','constant'): assert obs==corr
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
    print("E",E,"O",O)
    assert len(E)==6 and len(O)==9
    for i in range(4):
        u={zero:sp.S.One}
        for j in range(3):u=mul(u,cos(c) if j<i else cos(b))
        assert all(p in (a,b,c) or neg(p) in (a,b,c) for p in P(u))
    rows=[]; stat=[]
    for k,l in [(c,b),(b,c)]:
        out={t:run(k,l,t) for t in ('beta','J','lambda','constant','Jplus')}
        print("base",k,"perturb",l,"(normalized A, unnormalized B sign, unnormalized B current)",out)
        beta,J,L=[out[t][0] for t in ('beta','J','lambda')]
        rows.append([J,beta-J-L])
        stat.append([out['J'][1],out['lambda'][1]])
        assert out['Jplus'][0]==J
        assert out['constant'][1:]==(0,0)
        assert out['lambda'][2]==0
        assert all(out['beta'][i]==-out['J'][i]-out['lambda'][i] for i in (1,2))
        assert out['J'][2]!=0
    M=sp.Matrix(rows)
    N=sp.Matrix(stat)
    assert M.row(0)==sp.Matrix([[sp.Rational(105246,25),-sp.Rational(51030,25)]])
    assert N.row(0)==sp.Matrix([[sp.Rational(63,20),-sp.Rational(9,2)]])
    print("A matrix",M,"det",M.det())
    print("B matrix",N,"det",N.det())
    print("lambda over J null ratios",[-u/v for u,v in rows])
    assert M.det()!=0
    assert N.det()==-sp.Rational(24867,280)
    print("dual",M.inv())
    print("both gradient controls and two-ray rank PASS")
if __name__=="__main__":main()
