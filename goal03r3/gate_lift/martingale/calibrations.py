"""Independent finite and Gaussian calibrations. No random draws."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from mpmath import iv
from scipy.special import roots_hermitenorm
import numpy as np
R=iv.mpf
iv.dps=48
def rr(q):return R(q.numerator)/q.denominator
def finite():
    signs=(-1,1)
    beta=F(3,4);g=F('.628')
    def old(x):return F(x-1,4)
    def accept(x,s,r):return beta+s*F((x+1)*r+1,60)
    true=defaultdict(F)
    ref=defaultdict(F)
    expected=bound=flags=local=R(0)
    total=F()
    for x in range(3):
        t=old(x)
        for r1,h1,r2,h2 in product(signs,(False,True),signs,(False,True)):
            y=x;w=t;p=F(1,3);movie=[x==1]
            actual={s:1+s*t for s in signs}
            logs={s:R(0) for s in signs}
            charge=R(0);paired=R(0)
            for k,(r,h) in enumerate(((r1,h1),(r2,h2))):
                f=F(1+y+k,24)
                p*=(beta if h else 1-beta)/2
                oldw=w
                w+=f*r*(1-w*w)
                assert abs(w)<1
                for s in signs:
                    ell=1+s*f*r
                    # The real proposal disappears on rejection.
                    rej=sum((1+s*f*j)*(1-accept(y,s,j))/2 for j in signs)
                    ratio=accept(y,s,r)/beta if h else rej/(1-beta)
                    j=iv.log(rr(ratio))
                    actual[s]*=ell*ratio
                    logs[s]+=j
                    charge-=rr((1+s*w)/2)*j
                    paired-=rr((1+s*w)/2)*iv.log(rr(ell*ratio))
                if h:y=(y+r)%3
                movie.append(y==1)
            key=tuple(movie)
            density=sum(actual.values(),F())/2
            true[key]+=p*density
            ref[key]+=p
            expected-=rr(p)*iv.log(rr(density))
            kl=sum((rr((1+s*w)/2)*iv.log(rr((1+s*w)/(1+s*t))) for s in signs),R(0))
            flags-=rr(p)*sum((rr((1+s*w)/2)*logs[s] for s in signs),R(0))
            local+=rr(p)*charge
            bound+=rr(p)*(kl+paired)
            total+=p
    assert total==sum(true.values(),F())==1 and abs(local-flags)<R('1e-40')
    assert all(v==ref[k[::-1]] for k,v in ref.items())
    camera=sum((rr(v)*iv.log(rr(v/true[k])) for k,v in ref.items()),R(0))
    assert 0<camera<expected<bound
    print('finite reverse KL, coarse, path, variational',float(camera.b),float(expected.b),float(bound.b))
    print('flag cancellation error',abs(local-flags).b)
def gaussian(n,t,A):
    y,w=roots_hermitenorm(n)
    w=w/np.sqrt(2*np.pi)
    s,p=np.polynomial.legendre.leggauss(36)
    h=np.arctanh(t)
    def avg(r,fun):
        z=y*np.sqrt(2*r)
        return sum((1+v*t)/2*np.dot(w,fun(np.tanh(h+z+v*2*r))) for v in [-1,1])
    def entropy(x):
        return sum((1+v*x)/2*np.log((1+v*x)/(1+v*t)) for v in [-1,1])
    V=sum(c*avg(A*(r+1)/2,lambda x:x*x) for r,c in zip(s,p))*A/2
    X=avg(A,lambda x:x*x)
    assert abs(avg(A,lambda x:x)-t)<1e-12
    assert abs(avg(A,entropy)+V-A)<1e-12
    P=1-t*t
    U2=X-t*t+P*P*2*A-4*P*(A-V)
    assert -1e-12<U2<16*A*A/9
    exact=A-np.dot(w,np.log(np.cosh(h+np.sqrt(2*A)*y)/np.cosh(h)))
    assert 0<exact<V<A*t*t+A*A
    print('normal t,A, exact, variational, U second',t,A,exact,V,U2)
    c=.2
    def posterior(r):
        z=np.tanh(np.sqrt(2*r)*y)**2
        return np.dot(w,z*(1+4*c*(1-z)*(3-5*z)))
    F0=sum(q*posterior(A*(r+1)/2) for r,q in zip(s,p))*A/2
    z=np.sqrt(2*A)*y
    H=A+np.dot(w,-np.log(np.cosh(z))+c*np.tanh(z)**4)
    assert abs(F0-H)<1e-12
    print('continuous penalty test',H,F0)
if __name__=='__main__':
    finite()
    for t,A in [(0,.012),(.18,.04),(-.62,.06)]:gaussian(112,t,A)
