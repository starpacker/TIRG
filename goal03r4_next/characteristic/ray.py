"""Rational three-dimensional fixtures for conditional MH gate integration.
Static points only. No physical transitions are sampled or propagated.
"""
from fractions import Fraction as Q
from itertools import product
from math import lcm
zero=(0,0,0)
modes=[k for k in product(range(-3,4),repeat=3) if sum(j*j for j in k)<=9]
assert len(modes)==123
q={k:1+9*sum(j*j for j in k) for k in modes}
h=Q(1,1000)
g=Q(1,50)
# A Fourier dictionary has tuples of two rationals as coefficients.
def scale(a,s):
    return {k:(s*u,s*v) for k,(u,v) in a.items() if u or v}
def add(*args):
    out={}
    for a in args:
        for k,(u,v) in a.items():
            w,t=out.get(k,(0,0))
            out[k]=w+u,t+v
    return out
def dot(a,b):
    return sum((u*b[k][0]+v*b[k][1] for k,(u,v) in a.items() if k in b),Q(0))
def kin(a):
    return {k:(u*q[k],v*q[k]) for k,(u,v) in a.items()}
def ints(a):
    s=lcm(*(i.denominator for z in a.values() for i in z))
    return s,[(k,int(s*r),int(s*t)) for k,(r,t) in a.items() if r or t]
def conv(a,b,clip=False):
    p,A=ints(a);r,B=ints(b)
    out={}
    for (x,y,z),u,v in A:
        for (i,j,k),w,t in B:
            k=x+i,y+j,z+k
            if clip and k not in q:continue
            e,f=out.get(k,(0,0))
            out[k]=(e+u*w-v*t,f+u*t+v*w)
    return {k:(Q(e,p*r),Q(f,p*r)) for k,(e,f) in out.items() if e or f}
def energy(x,xx):
    return dot(x,kin(x))/2+dot(xx,xx)/24
def fixture(a=1,b=1):
    # All 123 real coordinate slots use a deterministic rational rule.
    X={zero:(Q(1,3),Q(0))};W={zero:(Q(-1,32)*b,Q(0))}
    for j,k in enumerate(modes):
        if k<=zero:continue
        x,y,z=k
        u=Q(4+(19*j)%17,117)*a
        v=Q(((37*j+6)%23)-11,87)*a
        r=Q(((19*j+1)%37)-18,352)*b
        t=Q(((23*j+6)%29)-14,344)*b
        if k==(1,0,0):t=-r
        for T,c,e in [(X,u*(-1 if j%2 else 1),v),(W,r,t)]:
            T[k]=c,e
            T[-x,-y,-z]=c,-e
    n={(1,0,0):(Q(1,2),Q(1,2)),(-1,0,0):(Q(1,2),Q(-1,2))}
    assert dot(W,n)==0 and dot(n,n)==1
    return X,W,n
def ray(X,W,n):
    # z(u)=X-hG(X)+W+u n, u~N(0,2h), W fixed perpendicular to n.
    xx=conv(X,X)
    G=add(kin(X),scale(conv(xx,X,True),Q(1,6)))
    grad=[]
    for j in range(3):
        v={k:(-3*k[j]*b,3*k[j]*a) for k,(a,b) in X.items()}
        grad.append(conv(v,v,True))
    F=add(*grad)
    A=h*g*g*dot(F,F)/4
    S=[g*dot(F,W)/2,g*dot(F,n)/2]
    y=add(X,scale(G,-h),W)
    Y=[y,n]
    YY=[conv(y,y),scale(conv(y,n),2),conv(n,n)]
    # dy reverse innovation numerator = X-z+hG(z).
    R=[]
    for k in range(4):
        H=add(*(conv(b,d,True) for i,b in enumerate(YY) for j,d in enumerate(Y) if i+j==k))
        term=scale(H,Q(1,6))
        if k<2:term=add(term,kin(Y[k]))
        term=scale(term,h)
        if k<2:term=add(term,scale(Y[k],-1))
        if not k:term=add(term,X)
        R.append(term)
    D=[Q(0)]*7
    def bilinear(U,V,w):
        for i,u in enumerate(U):
            for j,v in enumerate(V):D[i+j]+=w*dot(u,v)
    bilinear(Y,list(map(kin,Y)),Q(1,2))
    bilinear(YY,YY,Q(1,24))
    bilinear(R,R,1/(4*h))
    bilinear([W,n],[W,n],-1/(4*h))
    D[0]-=energy(X,xx)
    # Fourier argument Re(conj(k) Y_100), k=1+i.
    theta=[sum(y[1,0,0]),sum(n[1,0,0])]
    old=sum(X[1,0,0])
    return A,S,D,theta,old
def poly(c,x):
    return sum(a*x**j for j,a in enumerate(c))
if __name__=='__main__':
    import numpy as np
    for a in (1,Q(1,2)):
        for b in (1,2,3):
            X,W,n=fixture(a,b)
            A,S,D,R,m=ray(X,W,n)
            print('a,b,A,S,D0/root',a,b,float(A),[float(x) for x in S],float(D[0]),np.roots([float(z) for z in D[::-1]]))
