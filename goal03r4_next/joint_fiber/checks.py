"""Independent paired posterior and passive-density tests. Diagnostics, not the cube proof."""
import math,sys,itertools
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent))
from duplex import block
from math import log1p,log,tanh,atanh,cosh,sinh,sqrt,exp
L=1/math.expm1(1.37)
A=1+L
T=1.74
tau=.30
chi=exp(-tau)
cap=4.10
v=lambda t:(1+2*L)/(sqrt(1+2*L+(L*cosh(min(t,T)))**2)+L*cosh(min(t,T)))
def ent(p,q):
    return (p*log(2*p/(p+q))+q*log(2*q/(p+q)))/2
def sym(p,q,c):
    t=min(c,abs(log(p/q)))
    return .5*(abs(p-q)*(t+sinh(t))+(p+q)*(1-cosh(t)))
def line(a,b,c,d):
    # Rows are forward / reverse. Columns are positive / negative drive.
    p,q=(a+b)/2,(c+d)/2
    Z=(p+q)/2
    t=.5*log(p/q)
    w=v(abs(t))
    D=Z-w*sqrt(p*q)
    J=max(0,.5*(p-q)*log(p/q)-3.266*D)
    info=(ent(a,b)+ent(c,d))/2
    M=(sym(a,c,cap)+sym(b,d,cap))/2
    g=min(sqrt(a*b),sqrt(c*d))
    F=w*exp(-t),w*exp(t)
    l=[max(0,min(1.65,log1p(f/L),log((f+L)*u*chi/(A*g)))) for f,u in zip(F,(p,q))]
    H=[(f+L)*exp(-z)-L for z,f in zip(l,F)]
    raw=Z-sum(u*h for u,h in zip((p,q),H))/2-A*sum(l)/2
    Dplus=raw+A*sum(l)/2*(1-g/chi)
    reverse_draw=A*(Z-1-.5*log(p*q))
    assert -1e-11*Z<=D<=Dplus+1e-11*Z
    assert raw<=reverse_draw+1e-10*(1+Z)
    assert Dplus<=raw+A*1.65*max(0,1-g/chi)+1e-10*Z
    assert M<=3.24*Dplus+4.58*info+.95*J+2e-10*Z
    return np.array([Z,M,D,Dplus,info,J,raw,reverse_draw])
def finite():
    for arm in 'AB':
        R,den,_=block(0,arm,False)
        for loss in [False,True]:
            p,D0,_=block(1,arm,loss)
            m,D1,_=block(-1,arm,loss)
            assert den==D0==D1
            assert (p==m)==(arm=='A')
            tot=np.zeros(8)
            exact=0.
            for y in p:
                z=y[::-1]
                assert R[y]==R[z]
                w=line(p[y]/R[y],m[y]/R[y],p[z]/R[y],m[z]/R[y])
                tot+=w*(R[y]/den)
                exact+=p[y]/den*log(p[y]/p[z])
                u=R[y]/den
                assert abs(line(1,1,1,1)[1])<1e-13
            assert abs(exact-tot[1])<6e-14 and abs(tot[0]-sum(p.values())/den)<6e-15
            print('finite',arm,loss,'survival, KL, D, D+, kappa',*tot[:5])
def stress():
    # Raw support inequality including unbalanced triggers and censored test pairs.
    for t in (0,1,1.74,3,9):
        F=v(t)*exp(-t),v(t)*exp(t)
        for h,k in itertools.product([0,.1,1],repeat=2):
            H=F[0]*h,F[1]*k
            loss=sum(log((x+L)/(y+L)) for x,y in zip(F,H))/2
            for x,y in itertools.product([0,.01,.4,4,1000],repeat=2):
                z=(x+y)/2
                G=min(z,log(A/(L+v(T)*exp(-z))))
                assert sum(log((L+b*exp(-u))/A) for b,u in zip(H,(x,y)))/2>=-G-loss-1e-13
    for r in [0.,.1,.2,.3,.88,.95,.99999]:
        for y,z in itertools.product([0,.36,.808,.93,.99999999],repeat=2):
            for sig in (1,-1):
                line((1+r)*(1+y),(1+r)*(1-y),(1-r)*(1+sig*z),(1-r)*(1-sig*z))
def gaussian():
    # Full time-odd linear functional of an isotropic 5-frame Gaussian.
    for a in [.03,.32,1.2]:
        for arm in 'AB':
            def w(z):
                f=math.exp(-z*z/2)/math.sqrt(2*math.pi)
                p=exp(sqrt(a)*z-a/2);q=exp(-sqrt(a)*z-a/2)
                t=line(p,p,q,q) if arm=='A' else line(p,q,q,p)
                return f*t
            t=np.array([quad(lambda z:w(z)[i],-13,13,points=[-cap/(2*sqrt(a)),0,cap/(2*sqrt(a))] if cap<26*sqrt(a) else [0],limit=400)[0] for i in (0,1,2,3,4)])
            v=2*sqrt(a)
            cost=quad(lambda z:(1+exp(-z))*(ndtr((2*a-z)/v)-exp(z)*ndtr((-2*a-z)/v)),cap,130)[0]
            assert abs(t[1]+cost-2*a)<1e-10 and t[3]+1e-12>=t[2]
            print('gaussian',arm,a,'mean mass, V, D, D+, drive, log tail',*t,cost)
def phase():
    # Any bounded time-odd signed tilt of a reversible density is allowed.
    # These are D_v and D+ at the invisible modes' extreme response.
    for amp in (.05,.2):
        w=line(1+amp,1+amp,1-amp,1-amp)
        assert w[1]>0 and w[2]>0
        print('bounded signed tilt',amp,w[1],w[2])
    # Recheck actual angular attenuation and the common-m residual bound.
    from duplex_checks import pressure
    pressure()
if __name__=='__main__':
    assert __debug__
    stress()
    finite()
    gaussian()
    phase()
