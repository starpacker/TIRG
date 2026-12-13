"""4-mode oscillator, stationary and sign-blind. Deterministic algebra control."""
import numpy as np
from scipy.linalg import expm,solve_continuous_lyapunov
from scipy.stats import norm
W=np.diag([10,28,19,46])
D=np.zeros((4,4));D[0,2]=9;D[2,1]=-7
S=np.linalg.inv(W)
P=np.diag([1.,1.,-1.,-1.])
assert np.allclose(P@D@P,-D)
X=solve_continuous_lyapunov(W,D@S+S@D.T)
Y=solve_continuous_lyapunov(W,D@X+X@D.T)
M=np.kron(np.eye(3),-W)+np.kron(np.diag(np.ones(2),-1),D)
V=np.vstack([S,X,Y])
def f(t):
 v=(expm(t*M)@V)[8:]
 return v[0,1]-v[1,0]
# First derivative inserts generator in either word order.
d=(M@V)[8:]
assert np.isclose(d[0,1]-d[1,0],(f(1e-7)-f(0))/1e-7,rtol=1e-4)
print('derivative',d[0,1]-d[1,0])
for t in [.004,.008,.016,.08,.2,1]:
 l=.001;A=W-l*D
 C=solve_continuous_lyapunov(A,2*np.eye(4))
 Z=expm(-t*A)@C
 measured=(Z[0,1]-Z[1,0])/l**2
 assert abs(measured-f(t))<1e-11
 print('sample',t,f(t),measured)
# commensurate angular frequency can defeat interpolation at nonzero coupling
# counterexample to blindly interpolating the non-selfadjoint finite-drive law
h=.004
J=np.array([[0.,-1.],[1.,0.]])
B=np.eye(2)*10+J*(2*np.pi/h)
def g(t):
 R=expm(-t*B)
 return (R[0,1]-R[1,0])/10
assert all(abs(g(i*h))<1e-10 for i in range(1,30))
assert abs(g(h/4))>.15
print('alias',g(h/4),g(h))
