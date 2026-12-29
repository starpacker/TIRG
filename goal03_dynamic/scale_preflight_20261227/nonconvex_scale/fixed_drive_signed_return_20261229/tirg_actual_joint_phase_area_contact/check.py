import sympy as s
a,b=s.symbols('I_plus I_minus')
q=s.expand((a-b)*(288*a-72*b)+(a+b)*(180*a-36*b))
assert s.expand(q-36*((b-3*a)**2+4*a*a))==0
print("Direct phase-area quadratic",q,"=36[(I_minus−3I_plus)^2+4I_plus^2]")
