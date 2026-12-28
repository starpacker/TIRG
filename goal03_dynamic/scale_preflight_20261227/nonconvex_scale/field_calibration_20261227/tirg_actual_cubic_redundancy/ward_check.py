import sympy as s
y,e,u,r,H,a,lam,J,m,eps0=s.symbols('y e u r H a lam J m eps0', nonzero=True)
raw=-r*(y+m)-u*(y+m)**3/6+e*(y+m)**2+H
cent=s.Poly(s.expand(raw.subs(m,2*e/u)),y)
assert s.simplify(cent.coeff_monomial(y**3)+u/6)==0
assert cent.coeff_monomial(y**2)==0
assert s.simplify(cent.coeff_monomial(y)+(r-2*e**2/u))==0
assert s.simplify(cent.coeff_monomial(1)-(H-2*r*e/u+s.Rational(8,3)*e**3/u**2))==0
kin=s.simplify((a-2*m*(lam-J)).subs(m,2*e/u))
assert s.simplify(kin-(a-4*e*(lam-J)/u))==0
print('exact symbolic checks 5/5')
