import sympy as s
r=s.sqrt(2)
q=s.Matrix([1,s.Rational(1,2),s.Rational(1,4)])
B=s.Matrix([-1,2,0])
F=s.Matrix([0,-1,2])
W=(2*r*F-B)/(2*r-1)
for v in [B,W]:
 out=[s.simplify(sum(c*x**a for c,x in zip(v,q))) for a in [0,1,s.Rational(3,2),2]]
 print(out)
 assert out[:2]==[1,0]
 if v==B:assert s.simplify(out[2]-1/r+1)==0
 else:assert out[2]==0
print([float(x) for x in W])
