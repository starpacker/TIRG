"""Independent exact sign-product checks and solvable normal projection."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import exp,log,sqrt
from scipy.special import ndtr
from scipy.integrate import quad

def finite():
    # Complete proposals, including the passive decision filter.
    # Reciprocal likelihood factors on opposite proposal signs before normalization.
    # Build both signs tilted by u^sigma; normalize the common path costs.
    # State-dependent holding explicitly hides the proposal on rejection.
    data=defaultdict(lambda:[F() for _ in range(4)])
    def go(j,x,y,p,a,b,r):
        if j==4:
            for i,weight in enumerate((p,a,b,r)):data[y][i]+=weight
            return
        for direction in (-1,1):
            target=(x+direction)%4
            gate=F(1+(x+target)%3,4)
            t=F(2 if x%2==0 else 3)
            norm=2/(t+1/t)
            for z,u in ((target,gate),(x,1-gate)):
                v=u/2
                obs=y+(z//2,) if j in (1,3) else y
                go(j+1,z,obs,p*v,a*v*norm*t**direction,b*v*norm*t**(-direction),r*v*norm)
    for x in range(4):go(0,x,(),*[F(1,4)]*4)
    assert all(sum(m[j] for m in data.values())==1 for j in range(3))
    price=lambda i,k:sum(max(m[i]-k*m[0],0) for m in data.values())
    assert all(m[0]==data[y[::-1]][0] for y,m in data.items())
    assert all(m[1]*m[2]>m[3]**2 for m in data.values())
    # No drive-sign symmetry imposed on the readout. Price the two calls separately.
    for z,k,d,eta in product([F(3,4),F(5,4)],[F(1),F(3,2)],[F(1,4),F(1)],[F(1,2),F(4,5)]):
        C=(z+d*k)**2/(4*d*eta**2)
        true=sum(max(0,m[1]-C*data[y[::-1]][1]) for y,m in data.items())
        lower=sum(max(0,eta*m[0]-m[3]) for m in data.values())
        assert true<=price(1,z)+d*price(2,k)+(z+d*k)*lower/eta
    print('exact held proposals, all four projected fibers and 16 price tuples passed')
def gaussian():
    # Two independent N(+/-a,1) coordinates, including a hidden component b.
    # Observable score changes sign under reversal. Complete action (a²+b²)/2.
    for a,b in ((.3,.4),(.8,1.1),(.1,1.5)):
        act=(a*a+b*b)/2
        for s in (.25,.8,2.1):
            c=exp(s)
            H=ndtr(a-s/(2*a))-c*ndtr(-a-s/(2*a))
            def val(z):
                return ndtr(a/2-log(z)/a)-z*ndtr(-a/2-log(z)/a)
            best=1.
            for d in (.25,.4,.6,.9,1.):
                z=2*sqrt(c*d)*exp(-act)/(1+d)
                best=min(best,(1+d)*val(z))
            exact=quad(lambda x: (exp(-.5*(x-a)**2)-c*exp(-.5*(x+a)**2))/sqrt(6.283185307179586),s/(2*a),float('inf'),epsabs=1e-15)[0]
            assert 0<H<=best+1e-15 and abs(H-exact)<1e-12
            print('normal, a b s H upper',a,b,s,H,best)
if __name__=='__main__':
    finite()
    gaussian()
