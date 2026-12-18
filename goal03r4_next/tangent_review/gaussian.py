"""Closed five-frame Gaussian transform and second moments.
No generated paths. A hidden innovation can affect later visible frames.
"""
import numpy as np
import math
from scipy.special import gammainc
def phi(x):
    return 1. if x==0 else np.expm1(x)/x
def moment_double(x,y):
    # double integral exp(u v), 0 to x and 0 to y (signed limits)
    return x*y*math.fsum((x*y)**i/(math.factorial(i)*(i+1)**2) for i in range(28))
def moments(J,sigma,theta,c):
    a=theta[1];v=theta[0];s=np.array([1.,-1.])
    rho=J[0,1]/sigma;d=J[1,1]
    R=np.ones((2,2));B=0.;T=np.zeros(2);cost=0.
    pairs=np.outer(s,s)
    static=np.outer(c,c)
    E=np.exp(v*v*pairs)
    M=np.array([[moment_double(x,y) for x in a*s] for y in a*s])
    single=np.array([[y*phi(x*y) for y in a*s] for x in a*s])
    for i in range(64):
        # Z = sum_s c_s W_s (exp(s v xi-v^2/2)-1) + rho b xi
        cost+=np.sum(R*static*(E-1))+2*rho*v*(c*s)@T+rho*rho*B
        B=d*d*B+2*d*sigma*a*((c*s)@T)+sigma*sigma*np.sum(R*static*E*M)
        T=d*T+sigma*(E*R*single)@c
        R=R*np.exp(pairs*(v*v+a*a))
    return cost,float(np.sum(static*(R-1)))
def transform(J,sigma,theta,c,L,t):
    # Exponential tilt by exp(i t.Y). Terms below are divided by the
    # strictly positive passive observed characteristic function.
    ell=np.einsum('ijk,i->jk',L,t)
    s=np.array([1.,-1.])
    d=J[1,1];rho=J[0,1]/sigma
    v,a=theta
    w=c.astype(complex)
    b=0.j;z=0.j;check=0.j
    for l,r in ell:
        visible=np.exp(1j*s*v*l)
        hidden=1j*s*a*r
        z+=w@(visible-1)+1j*rho*l*b
        check+=w@(visible-1)
        b=d*b+sigma*(w*visible*s*a)@np.array([phi(h) for h in hidden])
        w*=visible*np.exp(hidden)
    return z,check
def run():
    frames=(48,52,56,60,64)
    sigma=.3
    for gamma in (0.,.065):
        J=np.array([[.83,gamma],[gamma,.92]])
        assert max(abs(np.linalg.eigvalsh(J)))<1
        S=sigma**2*np.linalg.inv(np.eye(2)-J@J)
        def P(t):return np.linalg.matrix_power(J,t)
        C=np.array([[(S@P(abs(i-j)))[0,0] for i in frames] for j in frames])+.04*np.eye(5)
        assert max(abs(C-C[::-1,::-1]).flat)<2.e-14
        L=np.array([[sigma*P(n-i-1)[0] if n>i else np.zeros(2) for i in range(64)] for n in frames])
        for v,a in [(0.,0.),(0.,.09),(.025,-.09)]:
            theta=np.array([v,a])
            m=L.sum(1)@theta
            q=m@np.linalg.solve(C,m)
            kl=.5*(m-m[::-1])@np.linalg.solve(C,m-m[::-1])
            s=np.array([1.,-1.])
            for c in (np.array([1.,0.]),np.array([.5,.5]),np.array([.5,-.5])):
                chi2=np.sum(np.outer(c,c)*np.expm1(q*np.outer(s,s)))
                cost,path=moments(J,sigma,theta,c)
                assert cost>=chi2-2e-14
                err=lost=0.
                for t in (np.array([1.,-2.,.4,.1,2.]),np.array([.7,1.,0.,0.,-.5]),np.ones(5)):
                    z,wrong=transform(J,sigma,theta,c,L,t)
                    true=c@np.expm1(1j*s*(t@m))
                    err=max(err,abs(true-z));lost=max(lost,abs(true-wrong))
                assert err<1e-13
                if a and gamma:assert lost>1.e-6
                if not (v or gamma):assert abs(cost)<1.e-12 and q==0
                if not v and not a:assert cost==path==q==0
                print('cross, visible, hidden, signs',gamma,v,a,*c,
                      'chi2, cost, path, single KL, transform error, missing transfer',chi2,cost,path,kl,err,lost)
if __name__=='__main__':
    assert __debug__
    run()
