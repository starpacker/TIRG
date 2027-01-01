"""Algebraic decoder for supplied polynomial coefficients, no SDE or data."""
from fractions import Fraction as Q
import numpy as np
from numpy.polynomial import Polynomial as Poly

def algebraic_estimate(force, derivative):
    """Numerical version of POLYNOMIAL_ZH.md, ascending real coefficients."""
    f, d, u = Poly(force), Poly(derivative), Poly([0.,1.])
    candidates = [0.,3.]
    # Extra stationary points from irrelevant sign choices remain feasible.
    for p in [f,d]+[(i*f+j*d-1e-6*u).deriv() for i in (-1,1) for j in (-1,1)]:
        for r in p.roots():
            if abs(r.imag) < 1e-7 and 0 <= r.real <= 3:
                candidates.append(r.real)
    return min(candidates, key=lambda t: (abs(f(t))+abs(d(t))-1e-6*t,-t))

if __name__ == '__main__':
    g = Q('.395')
    margin = 9*g-Q('4.19')-Q('.234')*Q('1.42')+Q('.132')*((Q('5.6')*g-Q('.008'))**2-Q('.000001'))/Q('.58')-Q('.003')
    assert margin > Q('.12')
    assert 30000*Q('.000001')<1
    assert algebraic_estimate([0],[0]) == 3
    for j in range(1,16):
        f = Poly([j/12,-2.,j/20,-1/18])
        d = f.deriv()*f+Poly([1,-j/12,0.1])
        v = algebraic_estimate(f.coef,d.coef)
        objective = lambda t: abs(f(t))+abs(d(t))-1e-6*t
        assert 0<=v<=3
        assert objective(v) <= np.min(objective(np.linspace(0.,3.,5001)))+1e-9
    print("OK: exact curvature margin",margin,"and synthetic polynomial candidates")
