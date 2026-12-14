from fractions import Fraction as F
import sympy as s
z,c,u,v=s.symbols('z c u v')
def E(p):
 return sum(coef*s.factorial2(n-1)*2**(n//2) for (n,),coef in s.Poly(p,z).terms() if n%2==0)
assert s.expand(E(c*c*(z*z-2)*z*(u*z+v*(z**3-6*z)/12))-c*c*(8*u+4*v))==0
r=list(range(48,65,4))
d=[sum(int(j<a)-int(j<b) for j in range(64)) for a,b in zip(r,r[::-1])]
assert d==[-16,-8,0,8,16]
print(d,F(45**2,4))
