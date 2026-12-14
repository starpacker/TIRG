import sympy as s
z=s.Symbol("z")
P=(2*z-1)*(2*s.sqrt(2)*z-1)/(2*s.sqrt(2)-1)
for name,f in [('A',P),('B',P*(2*z-1)),('C',P*(4*z-1)/3)]:
    print(name,[s.simplify(f.expand().coeff(z,i)) for i in range(4)])
    print([s.simplify(f.subs(z,u)) for u in (1,s.S.Half,s.sqrt(2)/4,s.S.One/4)])
    assert s.simplify(f.subs(z,1))==1
    assert all(s.simplify(f.subs(z,u))==0 for u in (s.S.Half,s.sqrt(2)/4))
assert s.simplify(P.subs(z,s.S.One/4))>0
