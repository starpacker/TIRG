"""Exact third generator powers for actual charge cameras. No path simulation."""
from static_drift_moment_diagnostic import CAM,jac_col,drift,FieldStrang,PARAM,H
from krylov_charge_features import Lb,target_L2
from scipy.fft import fftn,ifftn
import numpy as np,math
def prepare(M):
 k=M.keys[:,None,:];l=M.keys[None,:,:];q=k+l
 inds=np.ravel_multi_index(tuple((q%M.P).transpose(2,0,1)),(M.P,)*3).ravel()
 ql=np.sum(q*l,axis=2).ravel();K=M.K
 out=[]
 for weight in (np.ones((M.N,M.N)),np.broadcast_to(K[None,:],(M.N,M.N)),np.broadcast_to(K[:,None],(M.N,M.N))):
  wf=weight.ravel();count=np.bincount(inds,weights=wf,minlength=M.P**3).reshape((M.P,)*3)
  active=np.bincount(inds,weights=wf*ql,minlength=M.P**3).reshape((M.P,)*3)
  const=-np.sum((K+M.rs[0])*weight[np.arange(M.N),M.N-1-np.arange(M.N)])
  out.append((count,active,const))
 return out
def full_field(M,X):
 Z=np.zeros((len(X),M.P,M.P,M.P),complex);pos=M.keys%M.P
 Z[:,pos[:,0],pos[:,1],pos[:,2]]=X
 return ifftn(Z,axes=(-3,-2,-1))*M.P**3
def full_modes(M,Y):
 Z=fftn(Y,axes=(-3,-2,-1))/M.P**3;pos=M.keys%M.P
 return Z[:,pos[:,0],pos[:,1],pos[:,2]]
def gamma_fields(M,X,sq,pre):
 Xfull=np.zeros_like(sq);pos=M.keys%M.P;Xfull[:,pos[:,0],pos[:,1],pos[:,2]]=X
 gs=[]
 for count,active,const in pre:
  Z=-M.u/2*count*sq+18*M.g*active*Xfull;Z[:,0,0,0]+=const
  V=ifftn(Z,axes=(-3,-2,-1))*M.P**3
  assert np.max(abs(V.imag))<1e-7
  gs.append(V.real)
 return gs
def L2b(M,X,b,Y,sq,pre,lb):
 B=M.field(b);KY=M.field(X*M.K);KB=M.field(b*M.K);C=M.field(lb);KC=M.field(lb*M.K)
 g0,g1,g2=gamma_fields(M,X,sq,pre)
 l2ab=M.modes(C*KY+2*B*KB+Y*KC+2*g1+2*g2)
 l2sq=M.modes(2*(B*B+Y*C+2*g0))
 l2cube=M.modes(3*(2*Y*B*B+2*M.N*B+Y*Y*C+4*Y*g0))+6*M.N*b
 return -(M.K+M.rs[0])*lb+M.g*(l2ab-.5*M.K*l2sq)-M.u*l2cube/6
def dLb(M,X,b,Y,sq,p):
 # Exact complexified directional derivative with respect to signed Fourier mode p.
 idp=M.idx[tuple(p)];dx=np.zeros_like(X);dx[:,idp]=1
 db=jac_col(M,X,sq,p)
 V=full_field(M,dx);DV=full_field(M,db);KDV=full_field(M,db*M.K);KV=V*M.K[idp]
 B=M.field(b);KY=M.field(X*M.K);KB=M.field(b*M.K)
 ab=full_modes(M,DV*KY+B*KV+V*KB+Y*KDV)
 ss=full_modes(M,V*B+Y*DV)
 cc=full_modes(M,2*Y*V*B+Y*Y*DV)
 return -(M.K+M.rs[0])*db+M.g*(ab-M.K*ss)-M.u/2*cc-M.u*M.N*dx
def rowJ(M,X,sq,p):
 diff=np.asarray(p)-M.keys;dd=diff%M.P
 s=sq[:,dd[:,0],dd[:,1],dd[:,2]]
 ids=np.array([M.idx.get(tuple(z),-1)for z in diff]);z=np.zeros_like(s);ok=ids>=0;z[:,ok]=X[:,ids[ok]]
 row=-M.u/2*s-18*M.g*z*np.sum(diff*M.keys,axis=1)[None]
 i=M.idx[tuple(p)];row[:,i]-=M.K[i]+M.rs[0]
 return row
def third_targets(M,X,b,Y,sq,pre,cam,lb=None,l2b=None):
 if lb is None:lb=Lb(M,X,b,Y)
 if l2b is None:l2b=L2b(M,X,b,Y,sq,pre,lb)
 ps=CAM[cam];p2=tuple(-x for x in ps[1])if cam=='A'else ps[1];p3=tuple(-x for x in ps[2])if cam=='A'else ps[2]
 p=[np.array(p2),np.array(p3)];ids=[M.idx[p2],M.idx[p3]];deg=2 if cam=='A'else 1
 z=X[:,ids[0]];w=X[:,ids[1]]
 def df(seq):
  a=seq.count(0);c=seq.count(1)
  if a>deg or c>1:return np.zeros(len(X),complex)
  return math.factorial(deg)/math.factorial(deg-a)*z**(deg-a)*w**(1-c)
 bb=b[:,ids];cc=lb[:,ids];dd=l2b[:,ids]
 JJ=np.stack([rowJ(M,X,sq,x)for x in p],1)
 # derivative of b_i w.r.t X_{-j}
 J=np.stack([JJ[:,:,M.idx[tuple(-x)]]for x in p],2)
 dC=np.stack([dLb(M,X,b,Y,sq,tuple(-x))[:,ids]for x in p],2)
 Gam=np.einsum('sik,sjk->sij',JJ,JJ[:,:,::-1])
 YB=fftn(Y*M.field(b),axes=(-3,-2,-1))/M.P**3
 LJ=np.zeros_like(J)
 for i in range(2):
  for j in range(2):
   v=p[i]+p[j];idx=M.idx.get(tuple(v),-1)
   LJ[:,i,j]=-M.u*(YB[:,*(v%M.P)]+M.N*(np.all(v==0)))
   if idx>=0:LJ[:,i,j]+=18*M.g*(v@p[j])*b[:,idx]
 res=np.zeros(len(X),complex)
 for i in range(2):
  res+=df([i])*dd[:,i]
  for j in range(2):
   f2=df([i,j]);res+=f2*(bb[:,j]*cc[:,i]+2*dC[:,i,j]+cc[:,i]*bb[:,j]+bb[:,i]*cc[:,j]+2*Gam[:,i,j]+2*LJ[:,i,j])
   for k in range(2):
    f3=df([i,j,k]);vv=p[i]+p[j]+p[k];idx=M.idx.get(tuple(vv),-1)
    DJ=np.zeros(len(X),complex) if idx<0 else -M.u*X[:,idx]
    if np.all(vv==0):DJ+=18*M.g*((p[i]+p[j])@p[j])
    res+=f3*(bb[:,k]*bb[:,i]*bb[:,j]+2*(J[:,i,k]*bb[:,j]+bb[:,i]*J[:,j,k])+2*bb[:,k]*J[:,i,j]+4*DJ)
 return np.stack([l2b[:,M.idx[(1,0,0)]],res],1)
def check():
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;pre=prepare(M);k=np.arange(M.N)-M.i0
 X=(.04*np.cos(k)+.03j*np.sin(k))[None]
 def val(z):
  Y=M.field(z);b=drift(M,z);sq=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
  return np.stack([target_L2(M,z,b,Y,sq,cam)[0]for cam in ['A','B']])
 Y=M.field(X);b=drift(M,X);sq=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3;lb=Lb(M,X,b,Y);l2b=L2b(M,X,b,Y,sq,pre,lb)
 ex=np.stack([third_targets(M,X,b,Y,sq,pre,cam,lb,l2b)[0]for cam in ['A','B']]);f=val(X);lap=np.zeros_like(f)
 dirs=[np.eye(M.N,dtype=complex)[M.i0]]
 for j in range(M.i0+1,M.N):
  i=M.N-1-j
  for alpha in (1.,1j):
   v=np.zeros(M.N,complex);v[j]=alpha/np.sqrt(2);v[i]=np.conj(v[j]);dirs.append(v)
 eps=1e-4
 for v in dirs:lap+=(val(X+eps*v)-2*f+val(X-eps*v))/eps**2
 step=1e-6/max(1,np.linalg.norm(b));dd=(val(X+step*b)-val(X-step*b))/(2*step)
 er=np.abs(ex-lap-dd)/(1+abs(ex));print('L3 error',er.tolist(),'max',er.max(),flush=True)
 assert er.max()<1e-5,(ex,lap+dd)
if __name__=='__main__':check()
