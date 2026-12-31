"""Check current and divergence signs by exact Gaussian contractions.
This linear test has an observation with state-dependent gain and a
correlated latent component. It is not a simulation or a test of M1 limits.
"""
from math import prod
import sympy as s

x,y,z=s.symbols("x y z",real=True)
a,b,c=s.symbols("a b c",real=True)
D=s.Rational(1,11)
X=s.Matrix([x,y,z])
L=s.Matrix([[1,1,-1],[0,1,1],[0,0,1]])
C=L*L.T
# b=(-DI+J)C^-1 X and v=J C^-1 X. J is antisymmetric.
J=s.Matrix([[0,3,-2],[-3,0,1],[2,-1,0]])
v=J*C.inv()*X
drift=v-D*C.inv()*X
eta=s.Matrix([0,1+y*y,y*z])
div=sum(s.diff(eta[i],X[i]) for i in range(3))
score=-C.inv()*X
signed=s.expand(div+eta.dot(score))
k=s.diff(eta.dot(drift),x)
assert s.expand(k)!=0
offset=eta.dot(drift.subs(x,0))
assert s.expand(k*x+(offset+D*div)-eta.dot(v)-D*signed)==0

def moment(j):
    return 0 if j%2 else prod(range(1,j,2))
def expect(poly,subset):
    out=0
    for powers,coeff in s.Poly(s.expand(poly),*subset).terms():
        out+=coeff*prod(map(moment,powers))
    return s.expand(out)
def cond(poly):
    return expect(poly.subs({x:a+y-2*z}),[a])
assert s.expand(k*(x-cond(x))-(eta.dot(v)-cond(eta.dot(v)))-
                D*(signed-cond(signed)))==0
Y=L*s.Matrix([a,b,c])
def avg(poly):
    return expect(poly.subs(dict(zip(X,Y)),simultaneous=True),[a,b,c])
for phi in [1+x*y,z+x*y*z,x*y*y*z*z,y**3+z**2]:
    dphi=s.Matrix([s.diff(phi,i) for i in X])
    assert avg(phi*signed+eta.dot(dphi))==0
    assert avg(v.dot(dphi))==0
# Finite-dimensional weighted divergence isometry with a nonsymmetric derivative.
H=eta.jacobian(X)
assert avg(signed**2-eta.dot(C.inv()*eta)-s.trace(H*H))==0
print("PASS: state-dependent current, residual, conditional projection, divergence and isometry signs")
