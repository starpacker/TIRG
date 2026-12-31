"""Exact short-lag and time-reversal identities, no physical sampling."""
import sympy as s
from fractions import Fraction as Q
h=s.symbols("h",positive=True)
A=s.Matrix([[-1,3],[0,-2]])
C=s.Matrix([[s.Rational(5,2),s.Rational(1,2)],[s.Rational(1,2),s.Rational(1,2)]])
assert A*C+C*A.T==-2*s.eye(2)
E=(h*A).exp()
# eta(X_0) = L X_0. The past increment contributes a full divergence term.
L=s.Matrix([[1,2],[-4,3]])
P=(L.T*(E-s.eye(2))*C).trace()/(2*h)
B=(L.T*(s.eye(2)-C*E.T*C.inv())*C).trace()/(2*h)
D0=(L.T*A*C).trace()
assert s.limit(P,h,0)==D0/2
assert s.limit(B,h,0)==D0/2+s.trace(L)
assert s.limit(P+B,h,0)==(L.T*(A+C.inv())*C).trace()
# Discrete weighted overlap inequality with a reversal-invariant atom.
for n in (1,3,7,11):
    pts=range(-n,n+1)
    mass={(z,a):Q((3*z+7*a+2*z*a)**2+1) for z in pts for a in pts}
    overlap={(z,a):min(w,mass[z,-a]) for (z,a),w in mass.items()}
    assert sum((z-a)**2*w for (z,a),w in overlap.items())==sum(
        (z*z+a*a)*w for (z,a),w in overlap.items())
    assert sum(z*z*w for (z,a),w in overlap.items())<=sum(
        (z-a)**2*w for (z,a),w in mass.items())
print("PASS: exact asymmetric OU mid-frame correction and four reversal-overlap tests")
