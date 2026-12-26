"""Linear OU consistency exercise for visible-control entropy inequality."""
import numpy as np
from scipy.linalg import expm,solve_continuous_lyapunov
from scipy.integrate import quad
A=np.array([[-2.,.5],[.5,-1.]])
delta=np.array([.02,.03]);T=.016
t=np.linspace(0,T,5);C=solve_continuous_lyapunov(A,-2*np.eye(2));E=np.array([expm(A*u) for u in t]);obs=0
R=np.array([[(expm(A*abs(x-y))@C)[0,0] for y in t]for x in t])+np.eye(5)*.0003
m=np.array([(np.linalg.solve(A,(e-np.eye(2))@(2*delta)))[0]for e in E])
kl=float(m@np.linalg.solve(R,m)/2)
# Hidden h evolves under -1, constant forcing 2delta_H; u_O=2delta_O+.5 h.
control=lambda s:2*delta[0]+.5*(2*delta[1]*(1-np.exp(-s)))
fee=quad(lambda s:control(s)**2/4,0,T)[0]
assert kl<=fee<=T*np.linalg.norm(delta)**2
print('exact linear Gaussian numerical calibration: KL',kl,'visible control fee',fee)
