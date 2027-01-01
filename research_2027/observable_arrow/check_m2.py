"""Exact checks for M2_ZH.md. No trajectory generation."""
from sympy import Matrix, Rational as Q, eye, symbols, simplify, diff, cos, pi


def check():
    # B = R**2, no commutativity of B and A is assumed.
    R = Matrix.diag(2, 3, 5, 7)
    B = R * R
    A = Matrix([[0, 2, 1, -1], [-2, 0, 3, 4], [-1, -3, 0, -2], [1, -4, 2, 0]])
    assert A.T == -A and B*A != A*B
    K = R.inv()*A*R.inv()
    q = K.T*K
    assert K.T == -K
    for g in (Q(0), Q(1,7), Q(-5,3), Q(4)):
        P = (B-g*A).inv()
        S = (eye(4)+g*g*q).inv()
        assert (P+P.T)/2 == R.inv()*S*R.inv()
        if g:
            delta = P*A*P/(2*g)
            assert (delta+delta.T)/2 == -R.inv()*S*q*S*R.inv()

    # The harmonic system saturates the cross-test inequality for K.
    a,T,r,G,x=symbols("alpha T r Gamma x",positive=True)
    m=a+G*r
    R0=a*T/r*m/(m*m+x*r*r)
    Kz2=T/(m*m*(a/r+G))
    assert simplify(-diff(R0,x)-a*Kz2/(1+x*r*r/(m*m))**2)==0
    assert simplify(R0-a*T/(r*m)/(1+x*(r/m)**2))==0
    t=symbols("theta",real=True)
    for k in range(20):
        assert simplify(cos(k*(t+2*pi))-cos(k*t))==0

    # The strong convexity comparison uses a lower curvature r.
    s=symbols("s",positive=True)
    assert simplify(3*(r+s)-(r+3*s))==2*r
    assert G-3*(G/4)==G/4
    for rho in (Q(1,10), Q(1,2), Q(9,10)):
        for n in range(1,35):
            est=n+2*sum((n-k)*rho**(k-1) for k in range(1,n))
            assert est<=n*(1+2/(1-rho))
    print("PASS: skew resolvent, derivative, harmonic clock, contraction and correlated variance")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()
