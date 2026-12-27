"""Exact complexified coordinate gradient of Gaussian-averaged squared Wick feature.
For real-field directions beta, derivative = Re(sum_j grad_j beta_j).
"""
import numpy as np
def scatter_sum(a,idx,N):
 out=np.zeros((len(a),N),complex)
 order=np.argsort(idx,kind='stable');ii=idx[order]
 starts=np.r_[0,np.flatnonzero(np.diff(ii))+1]
 out[:,ii[starts]]=np.add.reduceat(a[:,order],starts,axis=1)
 return out
def grad_square(M,Z,V,p):
 i,j,I,J,K,W,T,ip=[p[z]for z in ('i','j','I','J','K','W','T','ip')]
 lc=p['lin']+3*np.dot(p['ctr'],V)
 mean=(Z[:,i]*Z[:,j])@W+(Z[:,I]*Z[:,J]*Z[:,K])@T+lc*Z[:,ip]
 grad=np.zeros_like(Z);grad[:,i]=2*W[None]*Z[:,j]
 a=3*T[None]*Z[:,J]*Z[:,K];grad[:,p['unique']]+=np.add.reduceat(a,p['starts'],axis=1);grad[:,ip]+=lc
 H=np.broadcast_to(p['H0'][None],(len(Z),len(p['H0']))).astype(complex).copy();H[:,p['map3']]+=6*T[None]*Z[:,K]
 u,v=p['keyi'],p['keyj']
 # 2 Re mean* dmean; derivative of one-contraction norm; derivative of two-contraction norm.
 g=2*mean.conj()[:,None]*grad
 g+=scatter_sum(2*V[u][None]*grad[:,u].conj()*H,v,M.N)
 g+=scatter_sum((V[I]*V[J]*6*T)[None]*H[:,p['map3']].conj(),K,M.N)
 return g
def check():
 from static_drift_moment_diagnostic import FieldStrang,PARAM,H,drift
 from wick_high_only_stein import setup_cube
 from wick_corrector_square_stein import gaussian_square
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;p,low,cfg,ref=setup_cube(M)
 k=np.arange(M.N)-M.i0;X=(.03*np.cos(k)+.02j*np.sin(k))[None];b=drift(M,X)
 err=0.
 for A,V,w in cfg:
  Z=A*X;beta=A*b;g=grad_square(M,Z,V,p)
  _,d=gaussian_square(M,Z,V,beta,np.zeros(M.N),p)
  err=max(err,np.max(abs(np.einsum('sn,sn->s',g,beta).real-d)/(1+abs(d))))
 print('complexified real-coordinate gradient audit',err,flush=True);assert err<1e-10
if __name__=='__main__':check()
