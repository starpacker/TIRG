import sympy as S
s,tau,g=S.symbols('s tau g',real=True)
k=g*(144*S.exp(-36*tau-144*s)-36*S.exp(-36*tau-36*s)-90*S.exp(-90*tau-90*s)-18*S.exp(-90*tau+18*s))
K=g*S.exp(-36*(tau+s))*(1-S.exp(-108*s))*(1-S.exp(-54*(tau-s)))
assert S.simplify(S.diff(K,s)-k)==0
assert S.simplify(K.subs(s,0))==S.simplify(K.subs(s,tau))==0
assert S.Rational(54)*5832/24==13122
print("Exact primitive derivative, both end points, and h^4 prefactor PASS")
