"""Independent algebra audit on nonreversible stationary Gaussian AR."""
import numpy as np,json
from scipy.linalg import solve_discrete_lyapunov
from pathlib import Path
A=np.array([[.62,.31],[-.14,.78]]);D=np.array([[.63,.12],[.12,.39]])
S=solve_discrete_lyapunov(A,D@D.T);O=np.diag([.83,.71]);U=np.diag([.6,.5])
T=A@S@A.T+D@D.T;V=O@S@O.T+U@U.T
a,b=np.diag(O);raw=(S@A.T)[1,0]-(S@A.T)[0,1]
delta=(S@(A-O).T)[1,0]-(S@(A-O).T)[0,1]
correction=(a-b)/(1-a*b)*(T[0,1]-V[0,1])
assert abs(raw-delta-correction)<1e-14 and abs(raw)>.01
out=dict(raw=float(raw),OU_difference=float(delta),stationarity_term=float(correction),identity_residual=float(raw-delta-correction),stationary_residual=float(np.max(abs(T-S))))
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
