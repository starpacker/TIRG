"""Exact true generator's first Krylov step for frozen camera charge targets."""
from static_drift_moment_diagnostic import CAM,jac_col
from scipy.fft import fftn
import numpy as np
def Lb(M,X,b,Y):
 B=M.field(b);KY=M.field(X*M.K);KB=M.field(b*M.K)
 lab=M.modes(B*KY+Y*KB);lab[:,M.i0]+=2*np.sum(M.K)
 lsq=2*M.modes(Y*B);lsq[:,M.i0]+=2*M.N
 lcube=3*M.modes(Y*Y*B)+6*M.N*X
 return -(M.K+M.rs[0])*b+M.g*(lab-.5*M.K*lsq)-M.u/6*lcube
def target_L2(M,X,b,Y,sqfull,cam):
 lb=Lb(M,X,b,Y);ip=M.idx[(1,0,0)]
 ps=CAM[cam];p2=tuple(-x for x in ps[1])if cam=='A'else ps[1];p3=tuple(-x for x in ps[2])if cam=='A'else ps[2]
 i,j=M.idx[p2],M.idx[p3];d=2 if cam=='A'else 1
 z,w=X[:,i],X[:,j];bi,bj=b[:,i],b[:,j]
 # L² z^d w = grad f·Lb + Hess f(b,b) + 2∑ Hess f_ij ∂_{-j}b_i
 der_i=d*z**(d-1)*w;der_j=z**d
 h_ii=d*(d-1)*z**(d-2)*w if d==2 else np.zeros_like(z)
 h_ij=d*z**(d-1)
 Jii=jac_col(M,X,sqfull,tuple(-t for t in p2))[:,i]
 Jij=jac_col(M,X,sqfull,tuple(-t for t in p3))[:,i]
 Jji=jac_col(M,X,sqfull,tuple(-t for t in p2))[:,j]
 L2=der_i*lb[:,i]+der_j*lb[:,j]+h_ii*bi**2+2*h_ij*bi*bj+2*(h_ii*Jii+h_ij*(Jij+Jji))
 return np.stack([lb[:,ip],L2],axis=1)
def check():
 from static_drift_moment_diagnostic import FieldStrang,PARAM,H,drift
 from static_active_hodge_projection import features
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;k=np.arange(M.N)-M.i0
 X=(.04*np.cos(k)+.03j*np.sin(k))[None]
 def lf(z):
  Y=M.field(z);b=drift(M,z);sq=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3;cube=M.modes(Y**3)
  res=[]
  for cam in ['A','B']:
   f,c=features(M,z,cam,Y,sq,cube)
   res.append(np.einsum('sjn,sn->sj',c[:,:2],b)[0])
  return np.array(res)
 Y=M.field(X);b=drift(M,X);sq=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
 ex=np.stack([target_L2(M,X,b,Y,sq,cam)[0] for cam in ['A','B']]);f=lf(X);lap=np.zeros_like(f)
 dirs=[np.eye(M.N,dtype=complex)[M.i0]]
 for j in range(M.i0+1,M.N):
  i=M.N-1-j
  for alpha in (1.,1j):
   v=np.zeros(M.N,complex);v[j]=alpha/np.sqrt(2);v[i]=np.conj(v[j]);dirs.append(v)
 eps=1e-4
 for v in dirs:lap+=(lf(X+eps*v)-2*f+lf(X-eps*v))/eps**2
 step=1e-6/max(1,np.linalg.norm(b));dd=(lf(X+step*b)-lf(X-step*b))/(2*step)
 err=np.max(abs(ex-lap-dd)/(1+abs(ex)));print('Krylov L² generator check',err);assert err<1e-5
if __name__=='__main__':check()
