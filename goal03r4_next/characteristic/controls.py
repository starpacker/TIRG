
"""Five-frame joint transforms. Exact integer chain checks and analytic noise tests."""
from pathlib import Path
import importlib.util
import itertools
from fractions import Fraction as Q
from math import sqrt, sin, cos, log
import numpy as np
from scipy.special import jv
root=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location("old_exact",root/'goal03r3/fold/exact.py')
old=importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
ys=list(itertools.product(range(3),repeat=5))
# Powers of the primitive cube root represented in Z[t]/(1+t+t^2).
p=np.array(ys)
a=(p@p.T)%3
w0=((a==0)*1-(a==2)).astype(object)
w1=((a==1)*1-(a==2)).astype(object)
def mul(x,y):
    a,b=x;c,d=y
    return (a*c-b*d,a*d+b*c-b*d)
def dot(x,M,y):
    a,b=mul(x,(M@y[0],M@y[1]))
    return a.sum(),b.sum()
def right(v,K,E):
    z=[None]*17
    f=(old.one,old.one*0)
    for i in range(16,-1,-1):
        if i<16:f=tuple(K@j for j in f)
        if i%4==0:f=mul(f,E[v[i//4]])
        z[i]=f
    return z
def inv(a,b):
    z=w0@a-w1@(a-b)
    assert (w0@b-w1@a==0).all() and (z%243==0).all()
    return z//243
def test_chain(arm,g,kill):
    K,F=old.chain(g)
    scale=(np.array([11,10,9]*2,dtype=object) if kill else old.one)
    H=408*max(scale)
    C=scale[:,None]*F
    K=scale[:,None]*K
    loss=H-K.sum(1)
    assert (loss>=0).all() and (K-C==np.diag(np.diag(K-C))).all()
    assert (np.diag(K-C)>0).all() and bool(max(loss)>0)==kill
    b=[old.one]
    for _ in range(56):b.append(K.T@b[-1])
    b=b[48:]
    D=[H*b[i][:,None]*K-K.T*b[i+1][None,:] for i in range(8)]
    assert all((d.sum(0)==b[i+1]*loss).all() for i,d in enumerate(D))
    E=old.read(arm)
    P=old.power(K,4)
    mass=[]
    for y in ys:
        z=b[0]*E[:,y[0]]
        for u in y[1:]:z=(z@P)*E[:,u]
        mass.append(sum(z))
    Z=6*H**64*10**5
    assert (sum(mass)<Z)==kill
    ref=w0@mass,w1@mass
    Ehat=[(E.sum(1),0*old.one),
          (E[:,0]-E[:,2],E[:,1]-E[:,2]),
          (E[:,0]-E[:,1],E[:,2]-E[:,1])]
    data={};terms={};centered={}
    for v in ys:
        r=right(v,K,Ehat)
        l=right(v[::-1],K,Ehat)
        terms[v]=[0,0];centered[v]=[0,0]
        data[v]=tuple(b[0]@c for c in r[0])
        for i,d in enumerate(D):
            a=l[16-i];z=r[i+1]
            edge=tuple(((c[:,None]-c[None,:])*d).sum(0) for c in a)
            pair=mul(edge,z)
            sink=mul(tuple(c*b[i+1]*loss for c in a),z)
            v0=dot(a,d,z)
            for j in range(2):
                t=pair[j].sum()
                assert t+sink[j].sum()==v0[j]
                terms[v][j]+=v0[j]*H**(7-i)
                centered[v][j]+=t*H**(7-i)
    diff=np.array([[terms[v][j]-terms[v[::-1]][j] for v in ys] for j in range(2)],dtype=object)
    wrong=sum(any(centered[v][j]-centered[v[::-1]][j]!=diff[j,k] for j in range(2)) for k,v in enumerate(ys))
    assert bool(wrong)==kill
    for j in range(2):
        assert (ref[j]==[data[v][j] for v in ys]).all()
        assert (diff[j]==[(data[v][j]-data[v[::-1]][j])*H**8 for v in ys]).all()
    direction=inv(*diff)
    assert (inv(*ref)==mass).all()
    assert all(z==H**8*(t-mass[ys.index(v[::-1])]) for t,v,z in zip(mass,ys,direction))
    if not kill and g==0:assert all(direction==0)
    rin=Q(0);rout=Q(0);gap=Q(0);bound=Q(0);kl=trial=0.
    for n,d in zip(mass,direction//H**8):
        m=Q(2*n-d,2*Z)
        x=Q(d,2*n-d)
        # Nontrivial mismatched positive background.
        u=x/4
        a=Q(1,243)
        assert abs(x)<Q(1,2)
        rin+=m*(x-u)**2
        rout+=m*m*(x-u)**2/a
        gap+=(m-a)**2/a
        def f(x):return x*log((1+x)/(1-x))
        def fp(x):return log((1+x)/(1-x))+2*x/(1-x*x)
        kl+=float(m)*f(x)
        trial+=float(m)*(f(u)+float(x-u)*fp(u))
    assert sqrt(rin)<=sqrt(rout)+5/8*sqrt(gap)
    assert trial-1e-14<=kl<=trial+270*float(rin)+1e-14
    print(arm,g,kill,'mass, KL, trial, E, sink required among 243',float(Q(sum(mass),Z)),kl,trial,float(rin),wrong)
    return data
def chain_checks():
    for arm in 'AB':
        test_chain(arm,0,False)
        for kill in (False,True):
            p=test_chain(arm,1,kill)
            q=test_chain(arm,-1,kill)
            assert (p==q)==(arm=='A')
            if arm=='B':
                assert all(p[v]==q[tuple(-k%3 for k in v)] for v in ys)
                assert any(p[v][1]!=p[v[::-1]][1] for v in ys)
def gaussian():
    # Stationary two-dimensional OU sampled at five times with additive noise.
    v=.1;c=.85
    k=np.array([[1,-1],[0,2],[-.5,.8],[1,.3],[.25,-1.]])
    for theta in (0.,.23,-.23):
        M=c*np.array([[cos(theta),-sin(theta)],[sin(theta),cos(theta)]])
        def characteristic(t):
            r=t[-1].copy()
            z=v*np.sum(t*t)
            for u in t[-2::-1]:
                z+=(1-c*c)*r@r
                r=M.T@r+u
            return np.exp(-.5*(z+r@r))
        S=np.block([[np.linalg.matrix_power(M if i>=j else M.T,abs(i-j)) for j in range(5)] for i in range(5)])+v*np.eye(10)
        reverse=np.arange(10).reshape((5,2))[::-1].ravel()
        R=S[reverse][:,reverse]
        kl=(np.trace(np.linalg.solve(R,S))-10)/2
        # Recover covariance from characteristic values by polarization.
        A=np.eye(10)
        f=lambda u:-2*log(characteristic(u.reshape(5,2)))
        fit=np.array([[(f(a+b)-f(a-b))/4 for b in A] for a in A])
        kl2=(np.trace(np.linalg.solve(fit[reverse][:,reverse],fit))-10)/2
        assert np.max(np.abs(fit-S))<1e-14 and abs(kl2-kl)<1e-13
        diff=characteristic(k)-characteristic(k[::-1])
        assert abs(characteristic(k)-np.exp(-.5*k.ravel()@S@k.ravel()))<1e-15
        assert (abs(diff)>1e-8)==bool(theta) and (kl>1e-8)==bool(theta)
        print('Gaussian angle, CF forward-reverse, KL',theta,diff,kl)
def phase():
    # Joint CF perturbation of the first low mode, all other test frequencies zero.
    for label,n,a,p,eta,t in [
        ('legacy', [30,30,30,-45,-45],sqrt(.2),1,.05,[30,30,30,45,45]),
        ('fiber', [0,90,-90,0,0],2,.001,.2,[0,90,90,0,0])]:
        n=np.array(n)
        t=np.array(t)/a
        assert abs(n).sum()==180 and n.sum()==0
        def bessel(k):
            return np.prod((1j)**abs(k)*jv(abs(k),a*t))
        h=np.arange(4096)*2*np.pi/4096
        def trapezoid(k):
            return np.prod(np.exp(1j*(a*t[:,None]*np.cos(h)+k[:,None]*h)).mean(axis=1))
        factor=np.exp(-.000748*(t@t)/4)*p*eta/2
        z=factor*(bessel(n)-bessel(n[::-1]))
        zp=factor*(trapezoid(n)-trapezoid(n[::-1]))
        assert abs(z)>1e-12 and abs(z-zp)<1e-10*abs(z)
        print(label,'delta joint CF, angular check error',z,abs(z-zp))
if __name__=='__main__':
    assert __debug__
    chain_checks()
    gaussian()
    phase()
