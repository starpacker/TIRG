"""Contract all leading residual-leg channels, grouped on disk to bound RAM."""
from precondition import *
from edge import add
import tempfile
f=np.load(out/'cache5.npz')
u,C,k,wt,y=[f[n] for n in ('u','C','k','wt','y')]
N=20000
T=C[N:].T@(wt[N:,None]*C[N:])
A=C.T@(wt[:,None]*C)
b=np.load(out/'gram.npz')
sel=canon(b['p']);D=b['X'][:,:4]
assert len(set(sel))==len(sel)
Y=np.zeros_like(D)
cross=np.load(out/'cachecross.npz');cz=cross['z'];cV=cross['V']
L=np.zeros((4,4))
G=np.zeros((4,4));count=0
def check_norm(p):
 scores=keys[p].sum(1)
 match=scores==scores.min(axis=1,keepdims=True)
 ii,jj=np.where(match)
 assert np.array_equal(np.sort(act[jj[:,None],p[ii]],axis=1),p[ii])
 fac=np.ones(len(p))
 for j in range(1,8):fac*=1+(p[:,:j]==p[:,j,None]).sum(1)
 return fac*match.sum(1)/(48*q[p].prod(1))
with tempfile.TemporaryDirectory() as tmp:
 files=[open(Path(tmp)/str(i),'wb+') for i in range(64)]
 for i in range(N):
  a,h,s=add(k[i],3)
  r=(s+keys[u[i]].sum(0)).argmin(1)
  z=np.sort(np.column_stack((act[r[:,None],u[i]],act[r[:,None],a])),axis=1)@(128**np.arange(8))
  sub=z%64
  # aggregate batches before writing
  if i%128==0:buf=[]
  buf.append(np.column_stack((z,6*i+np.rint(-6*h).astype(np.int64)-1)))
  if (i+1)%128==0 or i+1==N:
   a1=np.concatenate(buf);part=a1[:,0]%64
   perm=part.argsort();cut=np.bincount(part,minlength=64).cumsum()
   for g,h1 in zip(files,np.split(a1[perm],cut[:-1])):h1.tofile(g)
  if i%5000==0:print('expand',i,flush=True)
 for j,g in enumerate(files):
  g.seek(0);data=np.fromfile(g,dtype=np.int64).reshape(-1,2);g.close()
  if not len(data):continue
  z,inv=np.unique(data[:,0],return_inverse=True);count+=len(z)
  src=data[:,1]
  V=np.stack([np.bincount(inv,weights=-v[src//6]*((src%6+1)/6)) for v in C.T],axis=1)
  for block in np.array_split(np.arange(len(z)),1+len(z)//6000):
   p=z[block,None]//(128**np.arange(8))%128
   V[block]*=np.sqrt(check_norm(p))[:,None]
  G+=V.T@V
  ix=np.flatnonzero(cz%64==j)
  _,l1,l2=np.intersect1d(cz[ix],z,return_indices=True)
  L+=cV[ix[l1]].T@V[l2]
  ix=np.flatnonzero(sel%64==j)
  m1,h1,h2=np.intersect1d(sel[ix],z,return_indices=True)
  Y[ix[h1]]=V[h2]
  if j%10==0:print('reduce',j,count,flush=True)
R=G-Y.T@Y
print('count',count,'max selected diff',abs(Y-D).max())
assert np.linalg.eigvalsh(T-(Y-D).T@(Y-D)).min()>-1e-25
def measure(M):
 v=np.linalg.solve(M,y)
 return np.sqrt(M.diagonal())/abs(y),1/np.sqrt(v@y),v/v[0]
for name,M in zip(('full loose','retained','tail','excluded from 3892 retained'),(A,G,T,R)):print(name,*measure(M))
e=np.linalg.eigvalsh(np.linalg.solve(np.linalg.cholesky(R),np.linalg.solve(np.linalg.cholesky(R),T).T)).max()**.5
print('relative tail, lower',e,(1-e)*measure(R)[1])
_,l1,l2=np.intersect1d(cz,sel,return_indices=True)
L-=cV[l1].T@Y[l2]
np.savez(out/'full.npz',B=cV.T@cV,L=L,A=A,G=G,T=T,Y=Y,y=y)
