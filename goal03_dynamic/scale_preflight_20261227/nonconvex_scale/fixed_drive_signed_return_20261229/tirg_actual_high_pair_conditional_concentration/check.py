# Exact chain-rule test only. A small real discrete field does not approximate M1.
import sympy as s
x,y=s.symbols('x y')
B=s.Matrix([[1,0],[0,1],[1,1],[2,-1]])
m=s.Matrix([2,1,0,-1])
phi=m+B*s.Matrix([x,y])
f=s.matrix_multiply_elementwise(phi,phi)
f0=f-s.Matrix([3,2,1,4]) # any fixed conditional mean for derivative
T=s.Matrix([[1,2,0,1],[0,1,3,0],[-1,0,2,1],[2,0,0,1]])
D=s.diag(1,2,-1,3)
C=(f0.T*D*T*f0)[0]
exact=2*B.T*s.matrix_multiply_elementwise(phi,(D*T+T.T*D)*f0)
assert s.simplify(s.Matrix([s.diff(C,x),s.diff(C,y)])-exact)==s.zeros(2,1)
print("PASS exact chain rule of centered pair for arbitrary non-symmetric bounded multiplier; no physical simulation.")
