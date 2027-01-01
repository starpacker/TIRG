"""Deterministic algebra checks. No stationary M1 trajectory is acquired or fitted."""
import sympy as sp


def phase():
    # Generic field/active covariance at two times. No symmetry between cross lags.
    c, s, a, d, b, e, k = sp.symbols("c s a d b e k", real=True)
    H = sp.Matrix([[a, b], [e, d]])
    # Ordered pairs (Xc,Bc), (Xs,Bs). Spatial reflection cancels off-diagonal pairs.
    H4 = sp.diag(H, H)
    T = sp.Matrix([[1, 0, 0, 0], [-k*c, c, -k*s, s]])
    M = T * H4 * T.T
    assert sp.expand(M[0, 1]-M[1, 0]-c*(b-e)) == 0
    assert sp.simplify(M[1, 1]-(c*c+s*s)*(d-k*(b+e)+k*k*a)) == 0
    assert M[0, 1].subs(b, a*k) == 0
    assert M[1, 0].subs(e, a*k) == 0
    # Antisymmetric statistic on a three-frame movie, averaging both adjacent pairs.
    u0, u1, u2, x0, x1, x2 = sp.symbols("u0:3 x0:3")
    def stat(U, X):
        return sum(U[j+1]*X[j]-U[j]*X[j+1] for j in range(2))/2
    assert sp.expand(stat((u0,u1,u2),(x0,x1,x2)) +
                     stat((u2,u1,u0),(x2,x1,x0))) == 0


def trace_moments():
    # Rational noncommuting symmetric test. Checks the Hessian diffusion trace.
    A = sp.Matrix([[1, 2, 3], [2, -1, 1], [3, 1, 4]])
    Q = sp.Matrix([[2, 1, 0], [1, 3, 4], [0, 4, 2]])
    assert A*Q != Q*A
    x = sp.symbols("x")
    first = sp.trace(A*A*Q*Q)
    second = sp.trace(A*Q*A*Q)
    assert sp.diff(sp.trace((A+x*Q)**4),x,2).subs(x,0)==4*(2*first+second)
    assert abs(second)<=first
    assert sp.trace((A*Q+Q*A)**2)<=4*first
    # Time-sign test on a stationary rotational linear diffusion with D=1.
    # This tests signs and factors only. It is not the nonlinear physical model.
    r, w = sp.symbols("r w", positive=True)
    J = sp.Matrix([[0,-1],[1,0]])
    B = w*J
    b = -r*sp.eye(2)+B
    cov = sp.eye(2)/r
    assert sp.simplify(b*cov+cov*b.T+2*sp.eye(2))==sp.zeros(2)
    slope = sp.trace(b*cov*B.T-B*b*cov)
    epr = sp.trace(B*cov*B.T)
    assert sp.simplify(slope-2*epr)==0
    assert sp.simplify(-sp.trace(b*b*cov)-sp.trace(b)-epr)==0


def random_row():
    m,V,q,h,A,B,C,D,noise = sp.symbols("m V q h A B C D noise",positive=True)
    p0 = sp.Rational(1,2)
    p1 = 1/(2*m)
    estimate = p0/(V*p0)*V*q + m*p1/(V*p1)*V*A
    assert sp.simplify(estimate-q-m*A)==0
    def moment(t):
        return A+B*t+C*t**2/2+D*t**3/6
    def difference(t):
        return 2*(moment(0)+noise)-2*moment(t)-2*noise
    error = (difference(2*h)-2*difference(h))/(2*h**2)+C
    assert sp.simplify(error+D*h)==0


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    phase()
    trace_moments()
    random_row()
    print("PASS: two phases, cross-lag sign, noncommuting trace, EPR signs, sampling weights and curvature")

