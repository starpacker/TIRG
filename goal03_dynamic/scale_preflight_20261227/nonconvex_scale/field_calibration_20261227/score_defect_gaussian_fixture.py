"""Deterministic Gaussian algebra fixture, not physical data."""
import numpy as np
from numpy.polynomial.hermite import hermgauss
from pathlib import Path
import json
H=Path(__file__).parent
x,w=hermgauss(10);z=np.stack(np.meshgrid(np.sqrt(2)*x,np.sqrt(2)*x,indexing='ij'),-1).reshape(-1,2);p=(w[:,None]*w[None,:]).ravel()/np.pi
J=np.array([[0.,-1.],[1.,0.]])
a=((np.diag([.3,-.2]))@z.T).T;j=.7*(J@z.T).T;jt=j+a
bref=-(np.diag([1.3,.8])@z.T).T;b=j+bref+a
Sd=-.61*J;Sp=.23*J
r=jt-(Sd@bref.T).T
q=np.stack([z[:,0]**2-.8*z[:,1],z[:,0]*z[:,1]+.2*z[:,0]],1)
W=(Sp@bref.T).T+q
def E(a):return np.einsum('n,n...->...',p,a)
def dot(a,b):return np.einsum('ni,ni->n',a,b)
true=E(dot(j,W));curl=-np.sum(Sp*(.7*J-np.eye(2)))
trial=curl+E(dot(jt,q));exact=trial+E(dot(a,(Sp@jt.T).T-q));bound=np.sqrt(E(dot(r,r))*E(dot((Sp@jt.T).T-q,(Sp@jt.T).T-q)))
assert abs(E(dot(a,a))-E(dot(a,r)))<1e-13
assert abs(true-exact)<1e-13 and abs(true-trial)<=bound
# Conditional projection field transfer, Gaussian C positive definite.
C=np.array([[.02,.2],[.2,10.]])
cov=np.linalg.inv(C);L=np.linalg.cholesky(cov);v=z@L.T;h=0.;eta=C[1,1]
# j_h = J C x, F=j_h; for shift H, gradient correction Pgrad j_h = Delta J e0.
# Under μ_H shift m=Delta C^{-1} e0, covariance unchanged.
rs=[]
for d in [-2.,-.5,0.,.5,2.]:
    m=d*cov[:,0];vh=v+m;old=vh@C.T@J.T;new=v@C.T@J.T
    q0=E(old[:,0]**2);trueK=E(dot(new,new));oldK=E(dot(old,old));diff=oldK-trueK;cap=d*d*q0/eta
    assert abs(diff-d*d)<1e-11 and abs(diff-cap)<1e-11
    rs.append(dict(delta=d,exact_correction=float(diff),conditional_upper=float(cap)))
out=dict(scope='synthetic exact Gaussian quadrature/algebra fixture only',score_defect_identity_error=float(abs(E(dot(a,a))-E(dot(a,r)))),current_identity_error=float(abs(true-exact)),true=float(true),trial=float(trial),bound=float(bound),conditional_tilt=rs)
(H/'SCORE_DEFECT_GAUSSIAN_FIXTURE.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
