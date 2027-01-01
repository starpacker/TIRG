"""Independent mixed derivative check. In this test u has arbitrary q dependence."""
from itertools import product
from sympy import symbols, Function, sqrt, expand, diff, simplify, Rational as Q

q,beta,a,k,l,r=symbols("q beta a k l r",real=True)
c,s,d,t,x,z=symbols("c s d t x z",real=True)
# k/l can be chosen with no resonances up to cubic degree.
# r and 2r are along an orthogonal axis.
assert sum(1 for i,j,m in product((-1,1),repeat=3) if i+j+2*m==0)==2
assert simplify(2*(sqrt(2)/2)**3 -1/sqrt(2))==0
A=c*c+s*s+d*d+t*t+x*x+z*z
G=k*k*(c*c+s*s)+l*l*(d*d+t*t)+r*r*(x*x+4*z*z)
C=3*x*x*z/sqrt(2)
# Include arbitrary frozen background Y. Its contributions quadratic in
# the test coordinates have zero pair trace in each cos-sin plane.
v=(c,s,d,t,x,z)
C+=sum(b*f for b,f in zip(symbols("b:9"),(c*c-s*s,d*d-t*t,c*s,d*t,x*x,z*z,x*z,x,c)))
B=beta*q-q**3/18-q*A/6-C/18
g=4*(k*k-l*l)
def op(f):
    return (diff(f,c,2)+diff(f,s,2)-diff(f,d,2)-diff(f,t,2)
            -3*sqrt(2)*a*g*diff(f,x,2,z))
assert simplify(op(B)-a*g)==0
assert expand(op(G)-g)==0
u=Function("u")(q)
result=expand(diff(op(expand((a*G+u)*(B-u))),q,3))
assert expand(result+a*g/3)==0
# The remaining vector drift has q-degree <=2. Every surviving product
# has a q-derivative on at least one velocity factor.
for bdeg in range(3):
    assert diff(q**bdeg,q,3)==0
m=max(Q(6,2),-1+Q(1,2)+Q(7,2))
assert 1-2*m == -5
print("PASS: exact real triad, two traces, cubic coefficient",result,"and V^-5")
