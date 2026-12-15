"""Orientation-paired finite tests and an independently integrable Gaussian camera."""
from fractions import Fraction as F
import math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'fold'))
import exact
from mpmath import iv
from scipy.integrate import quad
from scipy.special import ndtr
Q=exact.ivq
iv.dps=55
def logit(x):return iv.log((1+x)/(1-x))
def finite(arm):
    pp,wing,Z=exact.fold(1,arm)
    T={y:F(sum([0,1,-1][(k-i)%3] for i,k in zip(y,y[1:])),4) for y in pp}
    mu=sum(T[y]*v for y,v in pp.items())/Z
    M=sum(T[y]**2*v for y,v in pp.items())/Z
    if mu<0:T={y:-t for y,t in T.items()};mu=-mu
    q=F(1,50)
    beta=2*q-q*q
    I=L=iv.mpf(0)
    J=E=0
    for y,p in pp.items():
        r=pp[y[::-1]]
        x=F(p-r,p+r)
        m=F(p+r,2*Z)
        u=max(-q,min(q,beta*mu*T[y]/M))
        J+=m*(2*x*u-u*u)
        E+=m*(x-u)**2
        I+=Q(m)*Q(x)*logit(Q(x))
        L+=Q(m)*(Q(x)*logit(Q(u))+Q(x-u)*2*Q(u)/(1-Q(u)**2))
    assert J>=beta*mu**2/M
    assert I>L+2*Q(E)
    a=max(q,max(abs(F(p-pp[y[::-1]],p+pp[y[::-1]])) for y,p in pp.items()))+F(1,20)
    f=Q(a)*logit(Q(a))-Q(q)*logit(Q(q))
    C=(f-Q(a-q)*(logit(Q(q))+2*Q(q)/(1-Q(q)**2)))/Q(a-q)**2
    assert I<L+C*Q(E)
    print(arm,'mu, M, J, E, lower, KL, upper',*(float(getattr(v,'mid',v)) for v in (mu,M,J,E,L+2*Q(E),I,L+C*Q(E))))
def gaussian(d,q,s):
    # Sufficient statistic t for two opposite Gaussian shifts. Absolute moment
    # under mixture equals positive-shift value for all even losses.
    a=math.tanh(s/2)
    z=math.log((1+q)/(1-q))
    b=z+2*q/(1-q*q)
    C=(s*a-z*q-b*(a-q))/(a-q)**2
    kink=(1-a)*(s+2*a/(1-a*a)-b-2*C*(a-q))
    def H(t):return ndtr(d-t/(2*d))-math.exp(t)*ndtr(-d-t/(2*d))
    def f(t):return (1+math.exp(-t)-8*C*math.exp(t)/(1+math.exp(t))**3)*H(t)
    def expect(fn):
        def g(y):
            t=2*d*y
            x=math.tanh(t/2)
            u=q*math.tanh(y)
            v=math.log((1+u)/(1-u))
            L=x*v+2*u*(x-u)/(1-u*u)
            return (math.exp(-(y-d)**2/2)+math.exp(-(y+d)**2/2))/math.sqrt(2*math.pi)*fn(x,u,L,t)
        return quad(g,0,13,points=[s/(2*d)],epsabs=1.e-13)[0]
    tail=kink*H(s)+quad(f,s,60,epsabs=1.e-13)[0]
    direct=expect(lambda x,u,L,t:max(0,x*t-z*q-b*(x-q)-C*(x-q)**2) if t>s else 0)
    assert abs(tail-direct)<3.e-12
    E=expect(lambda x,u,L,t:(x-u)**2)
    L=expect(lambda x,u,L,t:L)
    assert L+2*E<=2*d*d<=L+C*E+tail
    print('normal shifts',d,q,s,'tail',tail,'difference',tail-direct,'interval',L+2*E,2*d*d,L+C*E+tail)
if __name__=='__main__':
    for arm in 'AB':finite(arm)
    for d in (.25,.8,1.5):gaussian(d,.2,3.)
