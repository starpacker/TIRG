# Exact inverse derivative and signed trace density in a finite real test.
import sympy as s
x=s.symbols('x', real=True)
A=s.diag(2,3,4)
M=s.Matrix([[1,2,0],[0,1,1],[1,0,2]])
phi=s.Matrix([x,2*x+1,1-x])
H=A+M.T*s.diag(*[p*p for p in phi])*M
P=s.diag(1,0,1);T=s.diag(3,0,-2)
L=H.inv()
F=s.trace(T*P*L*P)
p0=s.Rational(2,5)
der=s.diff(F,x).subs(x,p0)
n=[(M*L*P*T*P*L*M.T)[i,i] for i in range(3)]
calc=-2*sum(phi[i]*s.diff(phi[i],x)*n[i] for i in range(3))
assert der==s.simplify(calc.subs(x,p0))
print("PASS exact signed trace derivative through full inverse; no numerical dynamics or physical data.")
