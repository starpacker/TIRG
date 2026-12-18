"""No model samples. Complex signed legs, a negative eigenvalue exactly -1."""
from fractions import Fraction as F
from itertools import product
import numpy as np
J=range(4)
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def star(a):return a[0],-a[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def scale(a,x):return a[0]*x,a[1]*x
def apply(P,f):
    return [tuple(sum(P[i,j]*f[j][k] for j in J) for k in (0,1)) for i in J]
def check():
    w=np.array([[0,1,0,7],[1,0,5,0],[0,5,0,2],[7,0,2,0]],dtype=object)
    d=w.sum(1);pi=[F(x,sum(d)) for x in d]
    P=np.array([[F(w[i,j],d[i]) for j in J] for i in J],dtype=object)
    assert all(pi[i]*P[i,j]==pi[j]*P[j,i] for i,j in product(J,repeat=2))
    v=np.array([1,-1,1,-1],dtype=object)
    assert np.array_equal(P@v,-v)
    def form(a,b):return sum(pi[i]*dot(a[i],b[i]) for i in J)
    def residual(f,x):return [sub(u,scale(v,x)) for u,v in zip(apply(P,f),f)]
    def norm(a):return form(a,a)
    X=[(3,-2),(1,4),(-2,3),(-1,-2)]
    Y=[(1,5),(2,-2),(7,-3),(-2,-1)]
    V=[mul(x,star(y)) for x,y in zip(X,Y)]
    def sq(X):return [dot(x,x) for x in X]
    def weighted(X,Y):return [scale(u,x) for u,x in zip(X,sq(Y))]
    def C(X):
        m=sum(x*p for x,p in zip(sq(X),pi))
        return [(x-m,0) for x in sq(X)]
    T=norm(V)
    x,y=F(8,9),F(3,7);b=x*y
    rj=form(weighted(X,Y),residual(X,x));rk=form(weighted(Y,X),residual(Y,y))
    c=sum(pi[i]*P[i,j]*dot(V[i],mul(sub(X[j],X[i]),star(sub(Y[j],Y[i])))) for i,j in product(J,repeat=2))
    R=form(V,residual(V,b))
    assert R==rj+rk-(1-x)*(1-y)*T+c
    A,B,D=3,4,2
    for l in range(1,5):
        K=np.linalg.matrix_power(P,l)
        L=l*(l-1)//2
        S=form(V,apply(K,V))
        assert abs(S-b**l*T-l*b**(l-1)*R)<=L*norm(residual(V,b))
        a=[form(weighted(f,g),apply(K,f)) for f,g in ((X,Y),(Y,X))]
        for (f,g,z,r),t in zip(((X,Y,x,rj),(Y,X,y,rk)),a):
            assert (t-z**l*T-l*z**(l-1)*r)**2<=L**2*norm(residual(f,z))*norm(residual(weighted(f,g),z))
        F0,F1=C(X),C(Y)
        h=sum(pi[i]*K[i,j]*sq(X)[i]*sq(Y)[j] for i,j in product(J,repeat=2))
        S0=sum((x*x)**j*(y*y)**(l-1-j) for j in range(l))
        error=h-T-S0*form(F0,residual(F1,1))-(x**(2*l)-1-S0*(x*x-1))*form(F0,F1)
        assert error**2<=L**2*norm(residual(F0,x*x))*norm(residual(F1,y*y))
        total=0
        for i,j in product(J,repeat=2):
            z=sub(sub(scale(mul(X[i],Y[i]),A),scale(mul(X[i],Y[j]),B)),scale(mul(X[j],Y[i]),D))
            total+=pi[i]*K[i,j]*dot(z,z)
        assert total==A*A*T+(B*B+D*D)*h+2*B*D*S-2*A*(D*a[0]+B*a[1])
        print('lag',l,'exact squared magnitude',total)
    interval=np.linalg.matrix_power(P,4)
    edge=np.array([[dot(X[i],Y[j])-dot(X[j],Y[i]) for j in J] for i in J],dtype=object)
    # Bipartite P^4 and edge function retain explicit negative-spectrum chains.
    b=(edge*interval).sum(1)
    second=sum(pi[i]*interval[i,j]*edge[i,j]**2 for i,j in product(J,repeat=2))
    assert second>0
    m=0;R=0
    for ids in product(J,repeat=5):
        x=pi[ids[0]];v=[]
        for i,j in zip(ids,ids[1:]):
            x*=interval[i,j];v.append(edge[i,j])
        m+=x*F(sum(v),4)**2
        R+=x*(v[0]-v[-1])**2
    pred=4*second
    for l in range(1,4):
        z=np.linalg.matrix_power(P,2*(l-1))@b
        pred-=2*(4-l)*sum(p*y*y for p,y in zip(pi,z))
    assert pred==16*m and m<=second/4
    print('P has -1, single-edge second and normalized four-edge second',second,m)
    # Free pair with reversal. Check 2*mu**2/M scaling using artanh(x)>=x.
    p,q=F(53,127),F(74,127)
    x=p-q
    for sign in [1,-1]:
        mu=sign*x
        assert 2*mu**2==2*x*x
        assert sum(2*x**(2*k)/F(2*k-1) for k in range(1,101))>2*mu**2
    print('reversal coefficient verified')
if __name__=='__main__':
    assert __debug__
    check()
