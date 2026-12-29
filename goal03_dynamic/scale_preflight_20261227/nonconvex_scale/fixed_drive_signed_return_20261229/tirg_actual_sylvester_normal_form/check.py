import sympy as s
g,mu=s.symbols('g mu')
Ax=s.Matrix([[-63,27],[27,-63]]);Az=s.Matrix([[-126,-54],[-54,-126]])
C=g*s.Matrix([[108,0],[252,216]])
M=s.Matrix([[0,0],[-1,0]])
assert C==4*g*(M*Az-Ax*M)
assert M*s.Matrix([0,1])==s.zeros(2,1)
X=s.Matrix(s.symbols('D W'));Z=s.Matrix(s.symbols('Zsum Zdiff'))
Y=X-4*g*M*Z
RX=s.Matrix(s.symbols('RD RW'));RZ=s.Matrix(s.symbols('RS RDdiff'));B=s.symbols('B')
LX=(Ax-mu*s.eye(2))*X+C*Z+RX
LZ=(Az-s.Rational(3,2)*mu*s.eye(2))*Z-108*g*s.Matrix([0,1])*B+RZ
assert s.simplify(LX-4*g*M*LZ-((Ax-mu*s.eye(2))*Y+2*g*mu*M*Z+RX-4*g*M*RZ))==s.zeros(2,1)
print("Collaborator Sylvester intertwiner and full variable-mass normal form exact PASS")
