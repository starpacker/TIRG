"""Exact checks of irreversible scalar readout, cutoff and entropy bound.
Tests product and sign identities, not a physical steady state."""
import sympy as s
from fractions import Fraction as Q
x,y,z,D=s.symbols("x y z D", real=True)
X=s.Matrix([x,y,z])
b=s.Matrix([-x**3+x*y, x*y+y**2+x**2*z, z*y**2-x**2*y-y*z+x])
eta=[s.Matrix([0,y+2*z,y*z]),s.Matrix([0,z*z-1,3*y+z])]
theta=x**2+3*y**2+z**2  # arbitrary scalar for the differentiation identity

def div(F):
    return sum(s.diff(F[i],X[i]) for i in range(3))
def deriv(f,H):
    return sum(s.diff(f,X[i])*H[i] for i in range(3))

scores=[H.dot(b)+D*div(H) for H in eta]
a=sum((theta*w*H for H,w in zip(eta,scores)),s.zeros(3,1))
R=sum(deriv(theta*w,H) for H,w in zip(eta,scores))
assert s.expand(a.dot(b)+D*div(a)-theta*sum(w*w for w in scores)-D*R)==0
assert a[0]==0
# A non-normalized score in this test makes losing div(eta) detectable.
assert s.expand(a.dot(b)+D*div(a)-theta*sum(H.dot(b)**2 for H in eta)-D*R)!=0
# For the entropy variational test, c is the bracket coefficient in (7).
for c in [Q(1,100),Q(9,7),Q(2),Q(500)]:
    lam=1/c
    for V in [1,8,125,10**9]:
        assert -lam*V+(lam*V)**2*(c/V)/2 <= -lam*V/2
# Reverse-law exponential and entropy sign, exact finite example.
# P(1)=4/5, P(-1)=1/5, lambda*V=log(4).
norm=Q(4,5)/4+Q(1,5)*4
assert norm==1 and Q(4,5)-Q(1,5)==Q(3,5)
print("PASS: signed Stratonovich product, cutoff derivative, 16 exponential compensators and reversal sign")
