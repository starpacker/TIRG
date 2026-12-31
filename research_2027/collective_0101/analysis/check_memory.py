"""Exact nonnormal OU algebra for MEMORY and STATIONARY. No M1 paths."""
import sympy as s

def zero(x):
    if isinstance(x,s.MatrixBase):
        for e in x:
            zero(e)
        return
    assert s.simplify(s.expand_complex(x))==0, x

A=s.Matrix([[-1,3,0],[0,-2,2],[0,0,-4]])
D=s.Rational(1,7)
t,h=s.symbols("t h",nonnegative=True,real=True)
E=(A*t).exp()
e=s.Matrix([1,0,0])
def integral(B):
    return B.applyfunc(lambda a: s.integrate(s.expand(a),(t,0,s.oo)))
def covariance(P):
    return 2*D*integral(E*P*E.T)
Id=s.eye(3)
C=covariance(Id)
zero(A*C+C*A.T+2*D*Id)
# Same-start memory of the field, shared-bath joint drift and increments.
L=E*C*E.T
zero(L.diff(t)+2*D*E*E.T)
zero(-A*L-L*A.T-2*D*E*E.T)
# Centered squared scalar observable, initial and bath contributions differ.
q=(e.T*C*e)[0]
p=(e.T*L*e)[0]
k=(e.T*E*E.T*e)[0]
zero(-(2*p**2).diff(t)-2*D*4*p*k)
zero((2*(q-p)**2).diff(t)-2*D*4*(q-p)*k)
# Time Gram of the scalar readout, including lagged diagonal transport.
g=E.T*e
G=integral(g*g.T)
zero(2*D*s.trace(G)-q)
gh=g.subs(t,t+h)
late=(e.T*E*C*E.subs(t,t+h).T*e)[0]
zero(late.diff(t)+2*D*(g.T*gh)[0])
zero(integral(g.T*gh)*2*D-e.T*C*E.subs(t,h).T*e)
# Constant projectors commute with conditional averaging in this example.
for w in [0,s.Rational(1,5),1,5]:
    v=(s.I*w*Id-A.T).inv()*e
    columns=s.Matrix.hstack(*s.Matrix.hstack(s.re(v),s.im(v)).columnspace())
    U=columns*(columns.T*columns).inv()*columns.T
    zero(U*U-U)
    zero((Id-U)*v)
    assert U.rank()==(1 if w==0 else 2)
    T=covariance(U)
    zero(A*T+T*A.T+2*D*(2*U-U**2))
    zero((e.T*T*e)[0]-2*D*s.trace(U*G))
    zero(s.re((e.T*T*v)[0])-D*(v.conjugate().T*v)[0])
    B=s.re(v*v.conjugate().T)
    assert B.rank()<=2
    assert 2*s.trace(B*B)>=s.trace(B)**2
print("PASS: nonnormal OU, linear and squared memory, time Gram, signed balance, four exact frequency masks")
