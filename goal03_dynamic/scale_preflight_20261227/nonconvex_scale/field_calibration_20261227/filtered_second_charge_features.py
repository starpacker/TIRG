"""Heat-filtered L²f, exact chain rule with anisotropic transformed diffusion.
The original physical generator always acts on the original state X.
"""
from static_drift_moment_diagnostic import CAM,drift
from krylov_charge_features import Lb,target_L2
from krylov_charge_third import gamma_fields,rowJ,dLb
from scipy.fft import fftn
import numpy as np,math
TIMES=(.003,.012,.045,.15)
def prepare(M):
 k=M.keys[:,None,:];l=M.keys[None,:,:];q=k+l
 inds=np.ravel_multi_index(tuple((q%M.P).transpose(2,0,1)),(M.P,)*3).ravel()
 ql=np.sum(q*l,axis=2).ravel();K=M.K;res=[]
 for t in TIMES:
  a=np.exp(-t*K);D=a*a;out=[]
  for weight in (np.broadcast_to(D[None,:],(M.N,M.N)),np.broadcast_to((D*K)[None,:],(M.N,M.N)),K[:,None]*D[None,:]):
   wf=weight.ravel();cnt=np.bincount(inds,weights=wf,minlength=M.P**3).reshape((M.P,)*3)
   active=np.bincount(inds,weights=wf*ql,minlength=M.P**3).reshape((M.P,)*3)
   const=-np.sum((K+M.rs[0])*weight[np.arange(M.N),M.N-1-np.arange(M.N)])
   out.append((cnt,active,const))
  res.append((a,D,out))
 return res
def common(M,X,b,pre):
 out=[]
 for a,D,pr in pre:
  Z=X*a;beta=b*a;Y=M.field(Z);B=drift(M,Z);F=M.field(B);V=M.field(beta)
  KY=M.field(Z*M.K);KB=M.field(B*M.K);KV=M.field(beta*M.K)
  sq=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
  C=Lb(M,Z,B,Y)
  # Weighted generator M_t b at Z, with directional drift beta=A_t b(X).
  MB=-(M.K+M.rs[0])*beta+M.g*(M.modes(V*KY+Y*KV)-M.K*M.modes(Y*V))-M.u/2*M.modes(Y*Y*V)-M.u*D.sum()*Z
  MB[:,M.i0]+=2*M.g*(D@M.K)
  U=M.field(MB);KU=M.field(MB*M.K);g0,g1,g2=gamma_fields(M,Z,sq,pr)
  MC=-(M.K+M.rs[0])*MB+M.g*M.modes(U*KY+F*KV+V*KB+Y*KU+2*g1+2*g2)-M.g*M.K*M.modes(V*F+Y*U+2*g0)-M.u/2*M.modes((2*Y*V+2*D.sum())*F+Y*Y*U+4*Y*g0)-M.u*M.N*beta
  YV=fftn(Y*V,axes=(-3,-2,-1))/M.P**3
  out.append((a,D,Z,beta,Y,sq,B,C,MB,MC,YV))
 return out
def second_filtered(M,data,cam):
 ps=CAM[cam];p2=np.array(tuple(-x for x in ps[1])if cam=='A'else ps[1]);p3=np.array(tuple(-x for x in ps[2])if cam=='A'else ps[2]);p=[p2,p3];ids=[M.idx[tuple(v)]for v in p];ip=M.idx[(1,0,0)];deg=2 if cam=='A'else 1
 fs=[];ls=[]
 for a,D,Z,beta,Y,sq,B,C,MB,MC,YV in data:
  z,w=Z[:,ids[0]],Z[:,ids[1]]
  def df(seq):
   a=seq.count(0);c=seq.count(1)
   if a>deg or c>1:return np.zeros(len(Z),complex)
   return math.factorial(deg)/math.factorial(deg-a)*z**(deg-a)*w**(1-c)
  bb=B[:,ids];cc=C[:,ids];bet=beta[:,ids];mb=MB[:,ids];mc=MC[:,ids]
  Jrow=np.stack([rowJ(M,Z,sq,v)for v in p],1)
  J=np.stack([Jrow[:,:,M.idx[tuple(-v)]]for v in p],2)
  dC=np.stack([dLb(M,Z,B,Y,sq,tuple(-v))[:,ids]for v in p],2)
  Gam=np.einsum('sik,sjk,k->sij',Jrow,Jrow[:,:,::-1],D)
  d=D[ids];MJ=np.zeros_like(J)
  for i in range(2):
   for j in range(2):
    v=p[i]+p[j];ix=M.idx.get(tuple(v),-1)
    MJ[:,i,j]=-M.u*(YV[:,*(v%M.P)]+D.sum()*np.all(v==0))
    if ix>=0:MJ[:,i,j]+=18*M.g*(v@p[j])*beta[:,ix]
  f=np.zeros(len(Z),complex);res=np.zeros(len(Z),complex)
  for i in range(2):
   f+=df([i])*cc[:,i];res+=df([i])*mc[:,i]
   for j in range(2):
    f2=df([i,j])
    f+=f2*(bb[:,i]*bb[:,j]+2*J[:,i,j])
    res+=f2*(bet[:,j]*cc[:,i]+2*d[j]*dC[:,i,j]+mb[:,i]*bb[:,j]+bb[:,i]*mb[:,j]+2*Gam[:,i,j]+2*MJ[:,i,j])
    for k in range(2):
     f3=df([i,j,k]);vv=p[i]+p[j]+p[k];ix=M.idx.get(tuple(vv),-1)
     DJ=np.zeros(len(Z),complex)if ix<0 else -M.u*Z[:,ix]
     if np.all(vv==0):DJ+=18*M.g*((p[i]+p[j])@p[j])
     res+=f3*(bet[:,k]*bb[:,i]*bb[:,j]+2*d[k]*(J[:,i,k]*bb[:,j]+bb[:,i]*J[:,j,k])+2*bet[:,k]*J[:,i,j]+4*d[k]*DJ)
  fs.append(np.stack([C[:,ip],f],1));ls.append(np.stack([MC[:,ip],res],1))
 return np.concatenate(fs,1),np.concatenate(ls,1)
def check():
 from static_drift_moment_diagnostic import FieldStrang,PARAM,H
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;pre=prepare(M);k=np.arange(M.N)-M.i0;X=(.02*np.cos(k)+.01j*np.sin(k))[None]
 # Direct L² at filtered Z via previous independently checked function.
 def val(z):
  out=[[],[]]
  for a,_,_ in pre:
   Z=z*a;Y=M.field(Z);B=drift(M,Z);sq=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
   for c,cam in enumerate(['A','B']):out[c].append(target_L2(M,Z,B,Y,sq,cam)[0])
  return np.array([np.concatenate(x)for x in out])
 b=drift(M,X);co=common(M,X,b,pre);ex=np.stack([second_filtered(M,co,cam)[1][0]for cam in ['A','B']])
 f=val(X);calc=np.stack([second_filtered(M,co,cam)[0][0]for cam in ['A','B']]);assert np.max(abs(calc-f)/(1+abs(f)))<1e-10
 lap=np.zeros_like(f);dirs=[np.eye(M.N,dtype=complex)[M.i0]]
 for j in range(M.i0+1,M.N):
  i=M.N-1-j
  for alpha in (1.,1j):
   v=np.zeros(M.N,complex);v[j]=alpha/np.sqrt(2);v[i]=np.conj(v[j]);dirs.append(v)
 eps=1e-4
 for v in dirs:lap+=(val(X+eps*v)-2*f+val(X-eps*v))/eps**2
 step=1e-6/max(1,np.linalg.norm(b));dd=(val(X+step*b)-val(X-step*b))/(2*step)
 er=np.abs(ex-lap-dd)/(1+abs(ex));print('filtered L² generator finite difference',er.tolist(),'max',er.max(),flush=True)
 assert er.max()<1e-5
if __name__=='__main__':check()
