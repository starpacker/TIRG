"""Separate the uniform-mode Hermite ladder from all other coordinates."""
from energy import *
from edge import decode
def form(k,N):
 idx,A,B=load(5);G=A+.02*B
 high=[p for p in idx if zero not in p and len(p)<=k]
 ix={p:i for i,p in enumerate(high)}
 def ids(l):return np.array([idx[orb(p+(zero,)*l)] for p in high])
 v0=ids(0);v1=ids(1)
 C0=G[v0][:,v0];C1=G[v0][:,v1]
 if k<=3:C2=G[v0][:,ids(2)]
 else:
  x,n,r,T=edge(idx)
  u=decode(x)
  back={orb(tuple(row)):i for i,row in enumerate(u) if (row==zero).sum()>=2}
  i2=[]
  for p in high:
   key=orb(p+(zero,zero))
   i2.append(idx[key] if key in idx else len(idx)+back[key])
  C2=sparse.hstack((G[v0],T.T.tocsr()[v0]),format='csr')[:,i2]
 Q=q[zero]
 R0=G[v1][:,v0]-C1/Q
 R1=G[v1][:,v1]-C0-2*C2/Q
 n=N+5
 D=sparse.diags(np.arange(1,n),-1,shape=(n,n))
 x=sparse.diags(np.ones(n-1),1)+D/Q
 id=sparse.eye(n)
 E=sparse.eye(len(high))
 L=0
 for a,h in [(id,C0),(x,C1),(x@x-id/Q,C2),(D,R0),(D@x,R1),(-D@(x@x@x-3*x/Q)/6,E),(D@D,E)]:
  L+=sparse.kron(a.tocsr()[:N+1,:N+1],h,format='csr')
 t=np.array([sum(q[i] for i in p) for p in high])
 deg=np.array(list(map(len,high)))
 m=weights(ix)[1]
 M=np.sqrt(np.concatenate([m*float(math.factorial(j))/Q**j for j in range(N+1)]))
 G=sparse.diags(1/M)@L@sparse.diags(M)
 return (G+G.T)*.5,np.concatenate([deg+j for j in range(N+1)]),np.concatenate([t+j*Q for j in range(N+1)]),M,high
def probe(k,N):
 S,n,t,M,ps=form(k,N)
 print('k,N',k,N,S.shape,S.nnz,flush=True)
 f=np.eye(1,len(t))[0]
 lo=0;hi=4
 for step in range(10):
  u=(lo+hi)/2
  a,z=eigsh(S+sparse.diags(u*n),k=1,which='LA',tol=1e-9,v0=f)
  f=z[:,0]
  print('u',u,'number',n@f**2,'energy',t@f**2,'L',f@(S@f),flush=True)
  if f@(S@f)>0:lo=u
  else:hi=u
  if f@(S@f)>0 and n@f**2>3.18:
   for cut in [50,100,250,500,1000,len(f)]:
    l=f.copy()
    l[np.argsort(-abs(l)*np.sqrt(1+t))[cut:]]=0
    l/=np.linalg.norm(l)
    if l@(S@l)>0 and n@l**2>3.18:
     print('success',cut,n@l**2,l@(S@l),flush=True)
     inds=np.flatnonzero(l)
     np.savez(here9/f'compact{k}.npz',pts=[ps[j%len(ps)]+(-1,)*(k-len(ps[j%len(ps)])) for j in inds],power=inds//len(ps),coef=(l/M)[inds])
     break
if __name__=='__main__':
 for k in (2,3,4):probe(k,16)
