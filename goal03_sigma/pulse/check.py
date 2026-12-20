"""Rational dual tests for the three-insertion envelope. No random inputs."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, prod
import json


def projections():
    a,b,c,d = (1,0,0), (1,1,0), (1,2,0), (-2,-1,0)
    actions = [(p,s) for p in permutations(range(3)) for s in product((-1,1),repeat=3)]
    def count(triple):
        return sum(all(tuple(x[p[j]]*s[j] for j in range(3))==tuple(t*u for u in x)
                       for x in triple) for p,s in actions for t in (-1,1))
    assert count([a,b,c])==count([a,b,d])==4 and len(actions)==48
    return Q(4,48)


def stencil():
    # Keep only e^{i(phi_c-2 phi_b)} on the early slice and a on the late leg.
    w = [Q(0)]*5
    for u,v,k in [(1,1,6),(1,2,-4),(2,1,-4),(1,3,1),(3,1,1),(2,2,1)]:
        for m in range(u,5-v):
            # C and both B's at m require the middle slot of the 1:4:1 average.
            w[v] -= Q(k*4,6*u*v*(5-u-v))
    assert w == [0,Q(-26,9),Q(7,6),Q(-2,9),0]
    return w[3]


def check():
    assert __debug__
    p,h = Q(1,8), Q(1,250)
    orb = projections()
    R = p*(24+14)/6+(1-p)*Q(6,100)
    T = -(1-p)*orb*Q(1,1000)
    assert R<1 and T<Q('-7.5e-6') and Q('.16')*24**2 < 123
    # Discrete harmonic cos(6 theta) times cos(theta)^i on 12 angles.
    def integral(i):
        return sum(Q(comb(i,j),2**i) for j in range(i+1) if (i-2*j+6)%12==0)
    assert [integral(i) for i in range(7)]==[0]*6+[Q(1,32)]
    amp_over_sqrt2 = p*orb*2*8*Q(1,2)*20**3*integral(6)
    split = prod(-Q(3+2*j,6) for j in range(3))
    assert split==-Q(35,72)
    # Integrate x^2/2 * min(x,1-x)/3 on [0,1].
    z = Q(1,2)
    volume = (z**4/4 + (1-z**3)/3 - (1-z**4)/4)/6
    assert volume==Q(7,576)
    attenuation = 1-h*(9+5*Q('2.974'))
    root = Q('1.41421356')
    assert root**2 < 2
    floor = h*root*amp_over_sqrt2*split*stencil()*volume*attenuation
    assert floor>Q('.00013994')
    return dict(scope='stationary radial relaxation only, not a physical path law',
                mean_R=str(R), triad=str(T), amplitude_over_sqrt2=str(amp_over_sqrt2),
                last_lag_weight=str(stencil()), branching=str(split),
                time_volume=str(volume), propagation_lower=str(attenuation),
                normalized_half_difference_lower=str(floor),
                normalized_price_strict_lower='0.00013994',
                raw_price_strict_lower=str(Q('.00013994')*h*h))


if __name__=='__main__':
    print(json.dumps(check(),indent=2))
