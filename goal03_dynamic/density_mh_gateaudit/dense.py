"""Deterministic checks of the four-corner equations, no Gaussian or physical samples."""
from pathlib import Path
import sys,ctypes as ct,itertools,json
from collections import Counter
from math import comb,factorial
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_mh_gate'))
import space
from numpy.linalg import norm
h=.001
s=np.sqrt(2*h)
MASS=1.858
k=np.asarray(space.k)
t=np.arange(13)
n=123
N=2197
waves=np.r_[k,k[1:]]
q=1+9*np.sum(waves*waves,axis=1)
Q=np.diag(q)
I=np.eye(n)
axis=np.array(list(itertools.product(t,repeat=3)))@k.T*(2*np.pi/13)
U=np.cos(axis)
E=np.column_stack((U[:,0],2**.5*U[:,1:],2**.5*np.sin(axis[:,1:])))
F=E.T/N
K=E@E.T
K2=K**2/N
K3=K**3/N
W=np.array([.46,.07,.12,.09,.155,.005,.10])
assert np.max(abs(F@E-I))<1e-13
def mat(f):return (F*f)@E
def top(f):
    z=sorted(f,reverse=True)
    return (123*sum(z[:17])+106*z[17])/N
def mult(f):return max(top(f),top(-f))
def vel(v):return np.outer(v,v)
def shells():
    V=[j for j in itertools.product(range(-3,4),repeat=3)if sum(i*i for i in j)<=9]
    r={p:1+9*sum(i*i for i in p)for p in V}
    a=Counter();b=Counter();c=Counter()
    for u,v in itertools.product(V,repeat=2):
        p=tuple(i+j for i,j in zip(u,v));t=r[u]+r[v]
        a[p]+=1;b[p]+=t;c[p]+=t*t
    plan=space.make()
    assert all(plan['k2'][i]==a[tuple(z)]for i,z in enumerate(space.p))
    rows=[]
    for z in waves.tolist():
        x=y=w=0
        for p,d in r.items():
            v=tuple(i-j for i,j in zip(z,p))
            x+=a[v];y+=b[v]+d*a[v];w+=c[v]+2*d*b[v]+d*d*a[v]
        rows.append((x,y,w))
    for key,r0 in zip(('k3','l3','m3'),zip(*rows)):assert np.array_equal(r0,plan[key])
    assert sum(r[0]for r in rows)==599011
    assert max(r[0]for r in rows)==7009
    assert [sum(q**j)for j in (1,2,3,4)]==[6495,408471,28106151,2042004183]
    return np.array(rows).T
def terms(x,tri):
    k3,l3,m3=tri
    xf=E@x
    G=Q@x+F@(xf**3)/6
    J=I-h*(Q+mat(xf**2)/2)
    T=I-h*(Q+MASS*I)
    P=(J-T)/s
    m=x-h*G
    u=E@m
    v=E@(Q@m)
    B=n*s*s
    C=s*s*sum(q)
    Z=s*s*sum(q*q)
    V=h**4*Z+h*h*B-2*h**3*C
    cov=h*h*C-h*B
    def moment(d):
        return sum((u**(d-2*j))*(B/2)**j*factorial(d)/(factorial(j)*factorial(d-2*j))for j in range(1+d//2))
    t=moment(2)
    a0=moment(3)
    t4=moment(4)
    t6=moment(6)
    t8=moment(8)
    z4=t4.mean()**.25
    z6=t6.mean()**(1/6)
    z8=t8.mean()**.125
    p=E@(F@a0)
    f=h*h*v-h*(u-xf)
    phi=u*f+cov
    phi2=t*(f*f+V)+4*u*f*cov+2*cov**2
    Kt=K2@t
    # Derived from the Wicks of the mixed centered quadratic products.
    A4=h*h*Q@Q+h*h/2*(Q@mat(t)+mat(t)@Q)+mat(phi)
    A6=h*h*(mat(u*p)/6+mat(t)@mat(t)/4+s*s*mat(Kt)/2+s*s*((F*u)@K2)@(E*u[:,None])+s**4*(F@K3@E)/2)
    A=A4+A6
    dg4=s*(h*Q@Q@m/2+h*Q@(F@a0)/12+
             F@(h*(v*t+2*C*u)/4-(2*a0-3*xf*t+xf**3)/12))
    dg6=s*h/24*(F@(t*p+6*s*s*u*Kt+6*s**4*(K3@u)))
    c=dg4+dg6
    # Independent directional coefficients of E D4, evaluating a polynomial at all fourth roots.
    def mean4(a):
        y=E@a;b=E@(Q@a)
        w=y**3+3*B*y
        q4=y**4+6*B*y*y+3*B*B
        off=(q4-2*xf*w+2*xf**3*y-xf**4).mean()
        return h*((b*b).mean()+Z-G@G+((b*w).mean()+3*C*(y@y/N+B))/3)/4-off/24
    circle=np.exp(2j*np.pi*np.arange(8)/8)
    Y=np.fft.fft([mean4(m+s*w*dg4/norm(dg4))for w in circle]).real/8
    extra6=h/144*(p@p+9*s*s*t@Kt+18*s**4*u@K3@u+6*s**6*599011*N)/N
    assert abs(Y[1]-norm(dg4))<1e-12
    def force():
        g=0
        for j in range(3):
            a=k[1:,j]*3*2**.5
            grad=(-np.sin(axis[:,1:])*(a*x[1:62])+np.cos(axis[:,1:])*(a*x[62:])).sum(axis=1)
            g+=grad*grad
        return .02*(F@g)
    e=force()
    a=norm(c)
    d=c/a
    gx=F@((a0-3*u*xf**2+2*xf**3)/12)-(I-J)@G/2
    mu=gx+T.T@c/s
    nu=gx+J.T@c/s
    Y4=s*mat(t-xf**2)/4
    YT=Y4+A@T/s
    YJ=Y4+A@J/s
    Yapp=Y4+A4@T/s
    Yapp[:,0]=YT[:,0]
    YC=Yapp.copy()
    YC[:,0]=YJ[:,0]
    alpha=.5*h*q*q*((1-h*q)**2-1)
    opD=max(np.abs(np.diag(T))[1:])
    opDelta=h*max(MASS,top(xf**2)/2-MASS)
    e6=h*h*(mult(u*p)/6+top(t)**2/4+s*s*mult(Kt)/2+s*s*n*top(u*u)+s**4*max(k3)/2)
    opA=h*h*82**2+h*h*82*top(t)+mult(phi)+e6
    for M,bd in [(A6,e6),(A,opA),(J-T,opDelta)]:assert norm(M,2)<=bd+1e-12
    UR=e6*opD/s
    gap=UR+opA*opDelta/s
    assert norm(Yapp-YT,2)<=UR+1e-12 and norm(YC-YJ,2)<=gap+1e-12
    sd=h*h*82*top(t4-t*t)**.5+top(phi2-phi**2)**.5
    H6=h*h*n**.5*(z8**4/4+n**.25*z4*z6**3/6)
    lop=opA-h*h*(82**2+1)/2
    lam=min(1.,(2*(norm(A@d-h*h*(82**2+1)*d/2)**2+lop**2+2*(sd+H6)**2))**.5/a)
    tr=[np.sum(q**i) for i in range(5)]
    b2=(h*h*tr[2]**.5*z4**2+(n*phi2.mean())**.5)**2
    beta=((h**4*tr[4]+2*h*h*(h*h*tr[3]*t.mean()+tr[2]*phi.mean())+b2)/2)**.5
    raw=[Y[0],norm(dg4),beta,*Y[2:5],Y[0]+extra6,a,np.hypot(norm(A@d),sd+H6),H6]
    def err0(w):
        y=E@w
        l=h*h*(E@(Q@w))-h*(y-1)
        v0=h*I[:,0]+(h*h*q-2*h)*w
        err1=(2*h*h*(tr[2]*np.mean(t*y*y))**.5+(n*np.mean((y*f+u*l)**2+V*y*y+B*l*l+2*cov*y*l))**.5)/2**.5
        f0=mat(y*f+u*l)+h*h*(mat(u*y)@Q+Q@mat(u*y))
        err2=(norm(f0)**2/2+s*s*np.sum(k3*v0**2+2*h*h*l3*w*v0+h**4*m3*w*w)/6)**.5
        rem=h*h*(n/2)**.5*((np.mean(y**4*t4))**.25*z8*z8+n**.25/6*(np.mean(y**4)**.25*z6**3+3*z4*np.mean(y**4*t8)**.25))
        return min(err1,err2)+rem
    B0,BJ0=err0(T[:,0]),err0(J[:,0])
    def cubic(r,spec):
        tt=h*r+(h*h*q-2*h)*spec
        return s*(np.max(k3*tt**2+2*h*h*l3*spec*tt+h**4*m3*spec*spec)/6)**.5
    a1=top(t4**.5*(K2@(t8**.5)))
    a2=n*top(p*p+9*s*s*(K2@(t*t))+18*s**4*n*(K2@(u*u))+6*s**6*599011)
    a3=n*(n*np.mean(t4))**.5*top(t8**.5)
    h6=h*h/2**.5*(a1**.5+a2**.5/6+a3**.5/2)
    def errh(L,eps):
        sp=np.diag(T)
        R=max(h*h*q*sp-h*(sp-1))+(h-h*h)*eps
        b2=2*h*h*(tr[2]*top(u*u))**.5*L+n**.5*(top(f*f)**.5*L+top(u*u)**.5*R)
        return np.hypot(b2/2**.5,cubic(1,sp)+eps*cubic(0,1))+h6*L
    Bh,BJh=errh(opD,0),errh(max(abs(1-h*(82+top(xf*xf)/2)),1-h),opDelta)
    wt=np.exp(.3*x@x-np.mean(xf**4)/24)
    def local(arm,gate):
        R,S,z0,z1,l0,l1,w=gate
        obs=[next(i for i,k0 in enumerate(k.tolist())if k0==t0)for t0 in [[1,0,0],[1,1,0],[1,2,0]if not arm else [2,1,0]]]
        V=obs+[i+61 for i in obs];hidden=sorted(set(range(n))-set(V))
        ev=np.zeros(n);ev[V]=e[V];ev/=norm(ev)
        eta=ev@d
        mm=norm(ev-eta*d)
        eps=np.sqrt(2)*w
        sd0=np.hypot(opA,sd+H6)
        if lam<1:eps=min(eps,eps*abs(eta)+.5*mm*(lam+sd0/a))
        C=min(S,(z1*a*abs(eta)+sd0/2)**2)/R
        co=1+5*C/W[-1]
        scalars=[wt,UR,C,B0,Bh,BJ0,BJh,lam,e6]
        pair=lambda z,h:np.diag(np.r_[z,np.full(n-1,h)])
        sq=lambda a:a.T@a
        gain=(2+.55+1/.55)/4
        J0=YJ[:,0]
        g=YJ.T@d
        Yn=Yapp.copy();Yn[:,0]=0
        ret=pair((BJ0+lam*norm(J0-d*(J0@d)))**2/.21,(BJh+lam*gap)**2/.39)+lam**2/.4*sq(Yn)
        acc=1.035*(1.55*sq(P-Yapp/2)+(1+1/.55)/4*sq(Yapp))
        acc+=gain*(vel(mu)+pair(1.25*B0**2,5*Bh**2+(1+1/.035)*UR**2))
        parts=[(lam*w*mm)**2*vel(nu),eps**2*sq(YC),pair(0,(z1+eps)**2*gap**2),
               pair(1.75*BJ0**2,(1+1/.75)*BJh**2)/4,(S-R)**2*vel(ev@P)/4]
        shared=acc+co*(6*w*w/R)*ret+5*sum(q/u for q,u in zip(parts,W[1:6]))-10*(1-S)*vel(alpha*x)
        D=1+alpha**2*24;D[0]=.25**2
        T0=I[:,hidden]/np.sqrt(D[hidden])
        vec=[]
        for z,l in itertools.product((z0,z1),(l0,l1)):
            atom=z*nu+l*g
            core=(1-(R+S)/2)*(ev@P)-l*eta*nu-z*(ev@YC)
            vec.extend([np.sqrt(1.2*co/R)*atom,np.sqrt(5/W[0])*core])
        return scalars,T0.T@shared@T0,np.array(vec)@T0
    return raw,local
