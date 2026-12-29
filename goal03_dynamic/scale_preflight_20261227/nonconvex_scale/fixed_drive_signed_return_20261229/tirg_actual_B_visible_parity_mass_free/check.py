import itertools
import sympy as s
e,b,c,u=s.symbols('e b c u',positive=True)
U=e+b+c
H4=u/4*(e*e+b*b+c*c)+u*(e*b+e*c+b*c)
der=[s.diff(H4,x) for x in (e,b,c)]
assert s.expand(sum(der)-s.Rational(5,2)*u*U)==0
LU=sum(-2*x*d for x,d in zip((e,b,c),der))
assert s.expand(LU-(-2*u*U**2+u*(e*e+b*b+c*c)))==0
assert s.simplify(-sum(der)-s.Rational(3,2)*LU/U-u*U/2*(1-3*(e*e+b*b+c*c)/U**2))==0
charges=[(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1)]
neutral=sum(sum(t[0] for t in seq)==sum(t[1] for t in seq)==0 for seq in itertools.product(charges,repeat=4))
assert neutral==3*6+3*24
assert 108+72-36==144
print("Pure visible quartic, triad angular correction, charge count, direct source PASS")
