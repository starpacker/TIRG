import numpy as np,json
from pathlib import Path
from physical_weak_score_galerkin import *
rng=np.random.default_rng(202612270614);X,p=sample(rng,12);w=realnoise(rng,len(X),N);v=realnoise(rng,len(X),N)
def bB(X):
 F,KF=M.field(np.stack([X,K*X]));return M.modes(F*KF)-.5*K*M.modes(F*F),-(1+K)*X-M.modes(F**3)/6
F,KF,W,KW=M.field(np.stack([X,K*X,w,K*w]));b,B=bB(X);DBw=M.modes(KF*W)+K*M.modes(F*W)-M.modes(F*KW)
Bfield=M.field(B);L=-(1+K)*B-M.modes(F*F*Bfield)/2-N*X
dot=lambda a,b:np.sum((a.conj()*b).real,axis=-1)
eps=1e-5;b1,B1=bB(X+eps*v);b2,B2=bB(X-eps*v)
err1=np.max(abs(dot((b1-b2)/(2*eps),w)-dot(v,DBw)))
# complete real orthonormal Fourier basis: test coefficient-space Laplacian B0
dirs=[]
for i in range(i0):
 u=np.zeros(N,complex);u[i]=u[N-1-i]=1/np.sqrt(2);dirs.append(u)
 u=np.zeros(N,complex);u[i]=1j/np.sqrt(2);u[N-1-i]=-1j/np.sqrt(2);dirs.append(u)
u=np.zeros(N,complex);u[i0]=1;dirs.append(u);dirs=np.array(dirs)
x=X[0:1];eps=.001;U=bB(x+eps*dirs)[1];V=bB(x-eps*dirs)[1];lap=(U+V-2*B[0]).sum(0)/eps**2
err2=np.max(abs(lap+N*x[0]));bc1=bB(X+eps*B)[1];bc2=bB(X-eps*B)[1]
err3=np.max(abs((bc1-bc2)/(2*eps)-N*X-L))
out=dict(scope='actual original passive Gibbs field finite-difference audit, no movie or KL',seed=202612270614,n=12,proposals=p,adjoint_identity_absolute=float(err1),complete_laplacian_absolute=float(err2),full_generator_directional_error_diagnostic=float(err3))
# directional FD of cubic B has known O(eps²) term from B-cubed; correct exact.
b3=-M.modes(M.field(B)**3)/6
out['full_generator_corrected_abs']=float(np.max(abs((bc1-bc2)/(2*eps)-eps**2*b3-N*X-L)))
assert err1<1e-5 and err2<1e-4 and out['full_generator_corrected_abs']<1e-7
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
