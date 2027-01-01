"""Exact identities for the reversible M2 three-frame theorem. No trajectory data."""
from math import factorial, prod
import sympy as s


def common_angle():
    # a=cos(t), q=sin(t). Integrate a^i q^j against a uniform angle.
    a,q,R,S,c,d=s.symbols("a q R S c d",real=True)
    x=R*a
    y=R*q
    l=S*(c*a-d*q)
    def moment(i,j):
        if i%2 or j%2:
            return s.Integer(0)
        return s.Rational(factorial(i)*factorial(j),
                          2**(i+j)*factorial(i//2)*factorial(j//2)*factorial((i+j)//2))
    def avg(p):
        return s.expand(sum(coef*moment(i,j)
                            for (i,j),coef in s.Poly(p,a,q).terms()))
    assert avg(x*x*(x*x+y*y)) == s.expand(s.Rational(4,3)*avg(x**4))
    assert avg(x*l*(x*x+y*y)) == s.expand(s.Rational(4,3)*avg(l*x**3))
    assert avg(x*x*(x*x+y*y)**2) == s.expand(s.Rational(8,5)*avg(x**6))
    assert avg(3*x*x+y*y)==4*avg(x*x)
    assert avg(x*l*(x*x+y*y))==R**3*S*c/2


def hermite():
    m,z,sigma=s.symbols("m z sigma",positive=True)
    for j in range(7):
        p=s.Poly(s.expand(sigma**j*s.hermite_prob(j,(m+sigma*z)/sigma)),z)
        avg=sum(coef*prod(range(1,n,2)) for (n,),coef in p.terms() if n%2==0)
        assert s.expand(avg-m**j)==0


def equations(D,b,alpha,U,V,W):
    M=s.Matrix([[2*V[1]-1,W[1]/alpha],[2*alpha*(V[2]-V[1]),W[2]]])
    y=s.Matrix([alpha*(U[0]-U[1]),-alpha**2*(U[2]-2*U[1]+U[0])])
    truth=s.Matrix([D,D**2+b**2])
    assert all(s.simplify(v)==0 for v in M*truth-y)
    return M,y


def eliminate():
    # Arbitrary complex W1,W2 and U0. No assumptions on detailed lag shape.
    D,b,alpha,u0,a1,a2,t1,t2=s.symbols("D b alpha u0 a1 a2 t1 t2",real=True)
    lam=-D+s.I*b
    W=[0,a1+s.I*t1,a2+s.I*t2]
    V=[s.Integer(1)]
    U=[u0]
    for n in [1,2]:
        V.append(V[-1]+lam*W[n]/alpha)
        U.append(U[-1]+lam*V[n]/alpha)
    reals=lambda z:list(map(s.re,z))
    equations(D,b,alpha,reals(U),reals(V),reals(W))


def harmonic():
    # Harmonic benchmark for signs and scale factors, not the quartic theorem.
    a,D,alpha,b=s.symbols("a D alpha b", positive=True)
    p=alpha/(alpha+a*D-s.I*a*b)
    U=[s.re(p**j)/a for j in range(3)]
    V=[a*x for x in U]
    W=[a*x for x in V]
    M,y=equations(D,b,alpha,U,V,W)
    det=a*alpha**2/((alpha+a*D)**2+a*a*b*b)
    assert s.simplify(M.det()-det)==0
    for av,dv,rate,bv in [(1,1,1,0),(2,1,1,-4),(3,2,10,1),(11,5,17,-3)]:
        sub={a:av,D:dv,alpha:rate,b:bv}
        sol=M.subs(sub).inv()*y.subs(sub)
        assert sol==s.Matrix([dv,dv*dv+bv*bv])
        assert 2*av*(sol[1]-sol[0]**2)/sol[0]==s.Rational(2*av*bv*bv,dv)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    common_angle()
    hermite()
    eliminate()
    harmonic()
    print("PASS: shared angle, Gibbs coefficients, deconvolution, complex resolvent, harmonic recovery")
