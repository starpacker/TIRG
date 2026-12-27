"""Deterministic 1D MALA bridge, exact rejection atoms plus density.
Checks local posterior Fisher lower bound. Toy only, not original 3D."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
h=.025;g=.12
def V(x):return .5*x*x+x**4/24
def G(x):return x+x**3/6
def H(x):return 1+x*x/2
def f(x):return g*(1+x*x)
def fp(x):return 2*g*x
def logq(x,y,active):
    diff=y-x+h*G(x)-(h*f(x) if active else 0)
    return -diff**2/(4*h)-.5*np.log(4*np.pi*h)
def L(x,y):return V(x)-V(y)+logq(y,x,False)-logq(x,y,False)
def logk(x,y):return logq(x,y,True)+min(0,L(x,y))
def k(x,y):return np.exp(logk(x,y))
def kx(x,y):
    d=y-x+h*G(x)-h*f(x)
    score=(1-h*H(x)+h*fp(x))*d/(2*h)
    if L(x,y)<0:
        d0=y-x+h*G(x);r0=x-y+h*G(y)
        score+=G(x)-r0/(2*h)-(1-h*H(x))*d0/(2*h)
    return score
def ky(x,y):
    d=y-x+h*G(x)-h*f(x);score=-d/(2*h)
    if L(x,y)<0:
        d0=y-x+h*G(x);r0=x-y+h*G(y)
        score+=-G(y)+(1-h*H(y))*r0/(2*h)+d0/(2*h)
    return score
def reject(x):return 1-quad(lambda y:k(x,y),-8,8,epsabs=1e-11,limit=200)[0]
def run(a,b,y,s):
    # conditional bridge q(x_t|a,b) with two true MALA transitions;
    # for distinct endpoints there are two one-reject atoms, not two-reject.
    ra=reject(a);rb=reject(b)
    la=ra*k(a,b);lb=k(a,b)*rb
    like=lambda z:np.exp(-.5*(y-np.sqrt(s)*z)**2)
    f0=lambda z:k(a,z)*k(z,b)*like(z)
    theta=lambda z:ky(a,z)+kx(z,b)+np.sqrt(s)*y-s*z
    # Gate kinks split quadrature explicitly, preserving piecewise derivative.
    pts=[-7.,7.,a,b]
    grid=np.linspace(-7,7,1401)
    for fn in (lambda x:L(a,x),lambda x:L(x,b)):
        for left,right in zip(grid,grid[1:]):
            if fn(left)*fn(right)<0:pts.append(brentq(fn,left,right))
    pts=sorted(set(pts))
    def integ(fun):return sum(quad(fun,l,r,epsabs=2e-13,epsrel=1e-11,limit=100)[0]for l,r in zip(pts,pts[1:])if r-l>1e-12)
    Z=integ(f0)
    w0=la*like(a);w1=lb*like(b);tot=Z+w0+w1;prob=Z/tot
    moment=lambda n:(integ(lambda z:z**n*f0(z))+w0*a**n+w1*b**n)/tot
    mu=moment(1);var=moment(2)-mu*mu
    fisher=integ(lambda z:f0(z)*theta(z)**2)/tot
    score=integ(lambda z:f0(z)*theta(z))/tot
    ibp=integ(lambda z:(z-mu)*f0(z)*theta(z))/tot
    assert abs(score)<1e-7 and abs(ibp+prob)<1e-7
    bound=prob*prob/fisher;assert bound<=var+1e-10
    print('endpoints, obs, s',a,b,y,s,'p_accept',prob,'var',var,'Fisher lower',bound,'fraction',bound/var)
if __name__=='__main__':
 for a,b in [(-.3,.2),(.5,1.1),(-1.,-.2)]:
    for s in [0.,.5,1.]:run(a,b,.4,s)
