"""Free-parabolic diagonal rational lift for exact actual-generator residuals.
No new physical calls. Generic damping denominator on monomials.
"""
from static_drift_moment_diagnostic import CAM
import numpy as np,math

def prepare(M):
 out={}
 def comp(q,shift):
  # Includes all ordered monomials, not only a selected band.
  q=np.asarray(q);part=q[None]-M.keys
  j=np.array([M.idx.get(tuple(z),-1)for z in part]);i=np.where(j>=0)[0];j=j[i]
  w2=1/(shift+M.K[i]+M.K[j])
  ij=M.keys[:,None,:]+M.keys[None,:,:]
  # q-i-j lies in the spherical retained set. Use dense integer lookup.
  R=M.R;tab=np.full((2*R+1,)*3,-1,dtype=int)
  tab[tuple((M.keys+R).T)]=np.arange(M.N)
  kq=q-ij;ok=np.all(abs(kq)<=R,axis=2);km=np.full(ok.shape,-1)
  km[ok]=tab[tuple((kq[ok]+R).T)];I,J=np.nonzero(km>=0);K=km[I,J]
  w3=1/(shift+M.K[I]+M.K[J]+M.K[K])
  ip=M.idx[tuple(q)];lap=6*np.sum(1/(shift+2*M.K+M.K[ip]))
  return (i,j,w2,I,J,K,w3,lap,ip)
 def pkey(cam):
  ps=CAM[cam];a=tuple(-x for x in ps[1])if cam=='A'else ps[1];d=tuple(-x for x in ps[2])if cam=='A'else ps[2]
  return a,d
 for cam in ['A','B']:
  p2,p3=pkey(cam);d=2 if cam=='A'else 1
  ks=[M.K[M.idx[p2]],M.K[M.idx[p3]]]
  out[cam]=[(tuple([1,0,0]),0,comp([1,0,0],10.))]
  for i,q in enumerate([p2,p3]):
   # Spectator damping remains in the denominator.
   shift=10.+(d-int(i==0))*ks[0]+(1-int(i==1))*ks[1]
   out[cam].append((q,shift,comp(q,shift)))
 return out
def coeffs(M,X,b,q,shift,pre,ps):
 i,j,w2,I,J,K,w3,lap,ip=pre
 q2=np.sum(X[:,i]*X[:,j]*w2,axis=1)
 l2=2*np.sum(b[:,i]*X[:,j]*w2,axis=1)
 q3=np.sum(X[:,I]*X[:,J]*X[:,K]*w3,axis=1)
 l3=3*np.sum(b[:,I]*X[:,J]*X[:,K]*w3,axis=1)+lap*X[:,ip]
 # ∂_{-p} for spectator gradients; precomputed directly from ordered tuples.
 der=[]
 for p in ps:
  k=M.idx[tuple(-np.asarray(p))];jj=M.idx.get(tuple(np.asarray(q)+p),-1)
  d2=np.zeros(len(X),complex) if jj<0 else 2*X[:,jj]/(shift+M.K[k]+M.K[jj])
  mask=I==k;d3=3*np.sum(X[:,J[mask]]*X[:,K[mask]]*w3[mask],axis=1)
  der.append(np.stack([d2,d3],1))
 return np.stack([q2,q3],1),np.stack([l2,l3],1),der
def rational_features(M,X,b,pre,cam):
 ps=CAM[cam];p2=np.array(tuple(-x for x in ps[1])if cam=='A'else ps[1]);p3=np.array(tuple(-x for x in ps[2])if cam=='A'else ps[2]);ps=[p2,p3]
 d=2 if cam=='A'else 1;i,j=[M.idx[tuple(p)]for p in ps];z,w=X[:,i],X[:,j]
 def df(seq):
  a=seq.count(0);c=seq.count(1)
  return np.zeros(len(X),complex)if a>d or c>1 else math.factorial(d)/math.factorial(d-a)*z**(d-a)*w**(1-c)
 vals=[];lvals=[]
 q,shift,p=pre[cam][0]
 f,lf,_=coeffs(M,X,b,q,10.,p,[])
 vals.append(f);lvals.append(lf)
 for i in range(2):
  q,shift,p=pre[cam][i+1]
  v,lv,der=coeffs(M,X,b,q,shift,p,ps)
  f=df([i]);ld=df([i,0])*b[:,M.idx[tuple(p2)]]+df([i,1])*b[:,M.idx[tuple(p3)]]
  cross=df([i,0])[:,None]*der[0]+df([i,1])[:,None]*der[1]
  vals.append(f[:,None]*v);lvals.append(f[:,None]*lv+ld[:,None]*v+2*cross)
 return np.concatenate(vals,1),np.concatenate(lvals,1)
def check():
 from static_drift_moment_diagnostic import FieldStrang,PARAM,H,drift
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;pre=prepare(M);k=np.arange(M.N)-M.i0;X=(.02*np.cos(k)+.01j*np.sin(k))[None]
 def val(z):return np.stack([rational_features(M,z,drift(M,z),pre,cam)[0][0]for cam in ['A','B']])
 b=drift(M,X);ex=np.stack([rational_features(M,X,b,pre,cam)[1][0]for cam in ['A','B']]);f=val(X);lap=np.zeros_like(f)
 dirs=[np.eye(M.N,dtype=complex)[M.i0]]
 for j in range(M.i0+1,M.N):
  i=M.N-1-j
  for alpha in (1.,1j):
   v=np.zeros(M.N,complex);v[j]=alpha/np.sqrt(2);v[i]=np.conj(v[j]);dirs.append(v)
 eps=1e-4
 for v in dirs:lap+=(val(X+eps*v)-2*f+val(X-eps*v))/eps**2
 step=1e-6/max(1,np.linalg.norm(b));dd=(val(X+step*b)-val(X-step*b))/(2*step)
 er=np.max(np.abs(ex-lap-dd)/(1+abs(ex)));print('rational generator FD',er,flush=True);assert er<1e-6
if __name__=='__main__':check()
