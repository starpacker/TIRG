"""Deterministic finite-difference audit of bounded-feature generator chain rule."""
import numpy as np
from scipy.fft import fftn
from static_drift_moment_diagnostic import FieldStrang,PARAM,H,drift
from static_active_hodge_projection import features
from static_joint_bounded_dual_residual import bounded
R=3;r,h=PARAM[R];M=FieldStrang(R,r,h,H).model
k=np.arange(M.N)-M.i0
X=(.08*np.cos(k)+.05j*np.sin(k))[None]
def raw(X):
 Y=M.field(X);sq=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3;cube=M.modes(Y**3);b=drift(M,X)
 out=[];dv=[]
 for cam in ['A','B']:
  f,c=features(M,X,cam,Y,sq,cube)
  lf=np.einsum('sjn,sn->sj',c,b);lf[:,-1]+=6*M.N*X[:,M.idx[(1,0,0)]]
  out.append(np.stack([f,lf],axis=1))
  dv.append(np.stack([np.sum(abs(c)**2,axis=2),np.sum(c*c[:,:,::-1],axis=2)],axis=1))
 return dict(cams=np.stack(out,1),derivs=np.stack(dv,1))
data=raw(X);a=np.maximum(3*abs(data['cams'][0,:,0,:]),.5)
psi=np.stack([bounded(data,c,a[c])[0][0] for c in range(2)])
L=np.stack([bounded(data,c,a[c])[1][0] for c in range(2)])
def value(z):
 d=raw(z);return np.stack([bounded(d,c,a[c])[0][0]for c in range(2)])
dirs=[np.eye(M.N,dtype=complex)[M.i0]]
for j in range(M.i0+1,M.N):
 i=M.N-1-j
 for alpha in (1.,1j):
  v=np.zeros(M.N,complex);v[j]=alpha/np.sqrt(2);v[i]=np.conj(v[j]);dirs.append(v)
eps=1e-4;lap=np.zeros_like(psi)
for v in dirs:lap+=(value(X+eps*v)-2*psi+value(X-eps*v))/eps**2
b=drift(M,X);step=1e-6/max(1,np.linalg.norm(b));dd=(value(X+step*b)-value(X-step*b))/(2*step)
err=np.max(abs(L-lap-dd)/(1+abs(L)))
print('relative chained generator finite difference',err)
assert err<2e-4
