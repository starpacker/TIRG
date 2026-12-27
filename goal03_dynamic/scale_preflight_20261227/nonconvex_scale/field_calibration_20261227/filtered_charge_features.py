"""Heat-filtered generator-polynomial lift: exact finite feature generator.
No dynamics; heat filtering is a mathematical change of features only.
"""
from static_drift_moment_diagnostic import CAM,drift
from krylov_charge_third import rowJ
from scipy.fft import fftn
import numpy as np,math
TIMES=(.005,.02,.08)
def filtered(M,X,b,cam):
 ps=CAM[cam];p2=np.array(tuple(-x for x in ps[1])if cam=='A'else ps[1]);p3=np.array(tuple(-x for x in ps[2])if cam=='A'else ps[2]);p=[p2,p3];ids=[M.idx[tuple(v)]for v in p];ip=M.idx[(1,0,0)];deg=2 if cam=='A'else 1
 fs=[];ls=[]
 for t in TIMES:
  scale=np.exp(-t*M.K);Z=X*scale;B=drift(M,Z);dZ=b*scale
  Y=M.field(Z);sq=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
  J=np.stack([rowJ(M,Z,sq,v)for v in [np.array([1,0,0]),*p]],1)
  # L_x b_i(Z) with coordinatewise damped diffusion; p_i nonzero.
  lb=np.einsum('sik,sk->si',J,dZ)-M.u*Z[:,[ip,*ids]]*np.sum(scale**2)
  z,w=Z[:,ids[0]],Z[:,ids[1]]
  def df(seq):
   a=seq.count(0);c=seq.count(1)
   if a>deg or c>1:return np.zeros(len(X),complex)
   return math.factorial(deg)/math.factorial(deg-a)*z**(deg-a)*w**(1-c)
  value=np.zeros(len(X),complex);Lvalue=np.zeros(len(X),complex)
  for i in range(2):
   value+=df([i])*B[:,ids[i]]
   Lvalue+=df([i])*lb[:,i+1]
   for j in range(2):
    f2=df([i,j]);Lvalue+=f2*(dZ[:,ids[j]]*B[:,ids[i]]+2*scale[ids[j]]**2*J[:,i+1,M.idx[tuple(-p[j])]])
  fs.append(np.stack([B[:,ip],value],1));ls.append(np.stack([lb[:,0],Lvalue],1))
 return np.concatenate(fs,1),np.concatenate(ls,1)
def check():
 from static_drift_moment_diagnostic import FieldStrang,PARAM,H
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;k=np.arange(M.N)-M.i0;X=(.02*np.cos(k)+.01j*np.sin(k))[None]
 def val(z):return np.stack([filtered(M,z,drift(M,z),cam)[0][0]for cam in ['A','B']])
 b=drift(M,X);ex=np.stack([filtered(M,X,b,cam)[1][0]for cam in ['A','B']]);f=val(X);lap=np.zeros_like(f)
 dirs=[np.eye(M.N,dtype=complex)[M.i0]]
 for j in range(M.i0+1,M.N):
  i=M.N-1-j
  for alpha in (1.,1j):
   v=np.zeros(M.N,complex);v[j]=alpha/np.sqrt(2);v[i]=np.conj(v[j]);dirs.append(v)
 eps=1e-4
 for v in dirs:lap+=(val(X+eps*v)-2*f+val(X-eps*v))/eps**2
 step=1e-6/max(1,np.linalg.norm(b));dd=(val(X+step*b)-val(X-step*b))/(2*step)
 er=np.max(np.abs(ex-lap-dd)/(1+abs(ex)));print('heat-filtered generator FD',er,flush=True);assert er<1e-6
if __name__=='__main__':check()
