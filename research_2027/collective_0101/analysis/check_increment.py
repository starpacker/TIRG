"""Exact first-order KL algebra for Gaussian readouts. No physical samples.
Stationary OU law N(0,I), forward and reverse drifts -D I +/- C.
Scale the common visible skew current and verify its cancellation.
"""
import sympy as s
D=s.Rational(1,125)
V=1/D
B=s.Matrix([[2,0],[0,3],[0,0]])
J=s.Matrix([[s.Rational(1,2),0,1],[0,s.Rational(1,3),-1]])
I=s.eye(2)
assert J*B==I
a0=s.Integer(2)
assert (I-J*J.T/a0**2).is_positive_definite
K=s.Matrix([[0,2,-3],[-2,0,1],[3,-1,0]])
def rate(R,N,A):
    H=R*R.T+N
    F=2*R*A
    return s.trace(F.T*H.pinv()*F)/(4*D)
count=0
for amp in [0,1,10**6]:
    C=s.zeros(2).row_join(-B.T).col_join(B.row_join(amp*K))
    assert C+C.T==s.zeros(5)
    full=B.row_join(amp*K)
    for R in (J, J[:1,:], J[:1,:].col_join(2*J[:1,:]),s.zeros(2,3)):
        N=s.zeros(R.rows)
        delta=rate(R,N,full)-rate(R,N,amp*K)
        Proj=R.T*(R*R.T).pinv()*R
        assert Proj*Proj==Proj
        assert delta==V*s.trace(B.T*Proj*B)
        count+=1
    for R in [J,J[:1,:],J[1:,:]]:
        N=s.eye(R.rows)-R*R.T/a0**2
        delta=rate(R/a0,N,full)-rate(R/a0,N,amp*K)
        assert a0**2*delta==V*R.rows
        count+=1
print("PASS:",count,"Gaussian rate differences, including singular readouts and a scaled visible background")
