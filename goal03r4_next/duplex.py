"""Shared bidirectional filters and nonlinear residual test. Static laws only."""
from fractions import Fraction as F
from pathlib import Path
import itertools,sys
import numpy as np
from mpmath import mp
mp.dps=85
home=Path(__file__).resolve().parent
old=home.parent/'goal03r3'
sys.path.insert(0,str(old/'fold'))
from exact import chain,read
def real(f):
    return mp.mpf(f.numerator)/f.denominator if type(f)==F else mp.mpf(f)
def k(x):return 2*x*mp.atanh(x)
def kp(x):return 2*(mp.atanh(x)+x/(1-x*x))
def phi(x,c):
    x=abs(x)
    return k(x) if x<mp.tanh(c/2) else (c+mp.sinh(c))*x+1-mp.cosh(c)
def coeff(r,c):
    assert 0<=r<mp.tanh(c/2) and c>=2
    a=c+mp.sinh(c)-kp(r)
    b=mp.cosh(c)-1+k(r)-(c+mp.sinh(c))*r
    assert min(a,b)>0
    if 2*b<a*(1-r):return a*a/(4*b),r+2*b/a
    return (c+1-mp.exp(-c)-k(r)-kp(r)*(1-r))/(1-r)**2,mp.mpf(1)
def stress():
    for c in list(map(mp.mpf,[2,3,6,15,122])):
        t=mp.tanh(c/2)
        for r in (mp.mpf(0),mp.mpf('.25'),t*mp.mpf('.98')):
            C,y=coeff(r,c)
            assert abs(C*(y-r)**2-phi(y,c)+k(r)+kp(r)*(y-r))<mp.mpf('1e-26')
            for a in range(-4,5):
                u=r*a/4
                for x in [mp.mpf(j)/50 for j in range(-50,51)]+[t,y,r,-t,-y,-r]:
                    q=phi(x,c)-k(u)-kp(u)*(x-u)
                    assert -mp.mpf('1e-26')<=q<=C*(x-u)**2+mp.mpf('1e-26')
            if r==mp.mpf('.25'):print('c,C(.25),argmax',int(c),mp.nstr(C,14),mp.nstr(y,12))
def kernel(g,loss):
    K,accept=chain(g)
    # Tilt both marked branches, including the rejection atom. Each source
    # has its own survival. Field inversion permutes the two triplets.
    survive=np.array([(100-i%3 if loss else 100) for i in range(6)],dtype=object)
    reject=np.diag(K-accept)
    assert min(reject)>0
    T=survive[:,None]*accept+np.diag(survive*reject)
    assert all(T.sum(1)==408*survive)
    return T,40800
def block(g,arm,loss):
    T,s=kernel(g,loss)
    e=read(arm)
    assert np.all(e.sum(1)==10)
    B=np.linalg.matrix_power(T,4)
    one=np.ones(6,dtype=object)
    a=[one@np.linalg.matrix_power(T,48)]
    h=[one]
    for j in range(4):
        a.append(a[-1]@B)
        h.append(B@h[-1])
    h=h[::-1]
    z=a[0]@h[0]
    D=6*s**64
    assert all(x@y==z for x,y in zip(a,h))
    assert (z<D)==loss
    # Store the two sides of each edge over their source denominators.
    pair=[]
    for j in range(4):
        f=B*h[j+1][None,:]
        b=B.T*a[3-j][None,:]
        assert np.array_equal(f.sum(1),h[j]) and np.array_equal(b.sum(1),a[4-j])
        assert np.array_equal(f*a[j][:,None],(B.T*a[j][None,:]*h[j+1][:,None]).T)
        den=h[j]*a[4-j]
        pair.append((f*a[4-j][:,None]+b*h[j][:,None],f*a[4-j][:,None]-b*h[j][:,None],2*den))
    # Prefix propagation on the tree of all possible readouts, twice the
    # half-sum and half-difference to keep the rational arithmetic integral.
    P=a[0]*h[0];Q=a[4]
    paths={(): (P+Q,P-Q,a[0])}
    moments=[F(0)]
    for j in range(5):
        nxt={}
        for y,(m,d,x) in paths.items():
            if j:
                U,V,L=pair[j-1]
                M,N=m[:,None]*U+d[:,None]*V,d[:,None]*U+m[:,None]*V
                assert np.all(M%L[:,None]==0) and np.all(N%L[:,None]==0)
                m,d=(M//L[:,None]).sum(0),(N//L[:,None]).sum(0)
                x=x@B
            for r in range(3):
                w=e[:,r]
                nxt[y+(r,)]=(m*w,d*w,x*w)
        paths=nxt
        S=sum(sum(v[0]) for v in paths.values())
        assert S==2*z*10**(j+1) and sum(sum(v[1]) for v in paths.values())==0
        moments.append(sum(F(sum(v[1])**2,sum(v[0])*2*D*10**(j+1)) for v in paths.values()))
        assert moments[-1]>=moments[-2]
    direct={y:sum(q[2]) for y,q in paths.items()}
    for y,(m,d,x) in paths.items():
        assert (sum(m+d),sum(m-d))==(2*direct[y],2*direct[y[::-1]])
    if g==0 and not loss:assert not moments[-1]
    return direct,s**64*6*10**5,moments
def report():
    for arm in 'AB':
        block(0,arm,False)
        for loss in (False,True):
            p,D,moments=block(1,arm,loss)
            neg=block(-1,arm,loss)[0]
            assert (p==neg)==(arm=='A')
            assert moments[-1]>0
            loss2=J2=F(0)
            T=I=mp.mpf(0)
            for y,v in p.items():
                r=p[y[::-1]]
                m=F(v+r,2*D);x=F(v-r,v+r)
                u=F(v-r,8*max(p.values()))
                loss2+=m*(x-u)**2
                J2+=m*(2*u*x-u*u)
                m,x,u=map(real,(m,x,u))
                T+=m*(k(u)+kp(u)*(x-u))
                I+=m*phi(x,122)
            assert loss2+J2==moments[-1]
            H=T+real(loss2)*coeff(mp.mpf('.25'),122)[0]
            assert max(T,2*real(J2))<=I<=H
            print('arm loss mass Q_0:4',arm,loss,float(F(sum(p.values()),D)),*[float(w) for w in moments[1:]])
            print('T J T+C*E | E',*[mp.nstr(w,14) for w in (T,I,H,real(loss2))])
if __name__=='__main__':
    assert __debug__
    stress()
    report()
