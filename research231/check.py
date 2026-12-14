import sympy as s
x,y,g,u,v=s.symbols("x y g u v")
X=(x,y)
k=(u,v)
F=(x*y+y**2,45*x**2+x*y)
a=(-46*x-x**3/4-x*y**2/2,-y-y**3/6-x*x*y/2)
dot=lambda a,b:sum(i*j for i,j in zip(a,b))
grad=lambda p:[p.diff(i) for i in X]
T=lambda p:dot(F,grad(p))
lap=lambda p:sum(p.diff(i,2) for i in X)
f=dot(k,F)
l=dot(k,k)+dot(a,k)
D=lambda p:lap(p)+dot(a,grad(p))+2*dot(k,grad(p))
L=lambda p:(l+g*f)*p+D(p)+g*T(p)
J=lambda p:sum(F[i].diff(X[j])*p.diff(X[i],X[j]) for i in range(2) for j in range(2))
b=-(D(f)+T(l))/2
B=lambda p:g*(b*p-dot(grad(f),grad(p))-sum(F[i].diff(X[j])*k[j]*p.diff(X[i]) for i in range(2) for j in range(2))-J(p))-g*g*(T(f)*p+dot([T(i) for i in F],grad(p)))/2
one=s.Integer(1)
exact=((l+g*f)**3-L(L(L(one))))/6-(B(L(one))+L(B(one)))/2
reduced=dot([T(i) for i in F],grad(l))/4+(D(T(f))+T(D(f))+T(T(l)))/12+dot(grad(f),grad(f))/6+(dot([dot(k,grad(i)) for i in F],grad(f))+J(f))/2
assert (exact.expand().coeff(g,2)-reduced).expand()==0
print('generic polynomial test passed, degree',s.Poly(reduced,u,v).total_degree())
print('axis leading drift with acceptance',45**2*(s.Rational(1,4)-s.Rational(1,12)))
