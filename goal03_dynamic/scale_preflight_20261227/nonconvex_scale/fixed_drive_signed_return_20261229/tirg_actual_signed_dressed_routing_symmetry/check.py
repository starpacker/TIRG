import sympy as s
from itertools import product
# finite compression exact check with complex real-field Fourier coefficients
I=s.I
m=lambda l: {0:s.Rational(7,2),1:s.Rational(1,5)+I/7,-1:s.Rational(1,5)-I/7,2:I/11,-2:-I/11}.get(l,0)
a=lambda k: 2+s.Rational(k*k,100)
def H(A,B):return s.Matrix([[a(k)*int(k==l)+m(k-l)for l in B]for k in A])
O=[-3,3];J=[-2,-1,0,1,2];q=1
def D(q):
 B=[x+q for x in J]
 return H(O,B)*H(B,B).inv()*H(B,O)
P=s.Matrix([[0,1],[1,0]])
assert (P*D(q).conjugate()*P-D(-q)).applyfunc(s.simplify)==s.zeros(2)
for T,e in [(s.eye(2),1),(s.diag(1,-1),-1),(s.Matrix([[0,I],[-I,0]]),1)]:
 assert P*T.conjugate()*P==e*T
 assert s.simplify(s.re(s.trace(T*D(-q)))-e*s.re(s.trace(T*D(q))))==0
print("PASS exact finite algebra; complex real-multiplier inversion parity of full dressed return, no physics simulation.")
