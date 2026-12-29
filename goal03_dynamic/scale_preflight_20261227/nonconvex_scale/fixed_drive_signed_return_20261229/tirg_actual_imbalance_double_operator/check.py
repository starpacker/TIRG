import sympy as s
z,g,m=s.symbols("z g m")
Ax=s.Matrix([[-63-m,27],[27,-63-m]])
Az=s.Matrix([[-126-s.Rational(3,2)*m,-54],[-54,-126-s.Rational(3,2)*m]])
C=g*s.Matrix([[108,0],[252,216]])
row=s.Matrix([[1,0]])
col=s.Matrix([0,1])
T=s.factor((row*(z*s.eye(2)-Ax).inv()*C*(z*s.eye(2)-Az).inv()*col)[0])
assert s.factor(T.subs(m,0))==0
den=((z+63+m)**2-729)*((z+126+s.Rational(3,2)*m)**2-2916)
assert s.factor(T*den-2916*g*m)==0
assert 27*252==108*63 and 27*216==108*54
assert 27*216*(-108)+108*(-54)*(-108)==0
print("Exact bare transfer zero at μ=0, actual constant mass numerator:",s.factor(T*den))
print("Joint kinetic-path cancellation verified.")
