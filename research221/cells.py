import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parent
exec((root/'research220/run.py').read_text().split('def calc')[0])
def group(t):
 syndrome=np.bitwise_xor.reduce(np.where(t,0,np.arange(1,113)))
 if syndrome>112:return t[None,:]
 code=t.copy()
 if syndrome:code[syndrome-1]^=True
 ans=np.tile(code,(113,1))
 ans[1:]^=np.eye(112,dtype=bool)
 assert np.array_equal(ans[syndrome],t)
 return np.concatenate([ans[syndrome:syndrome+1],np.delete(ans,syndrome,axis=0)])
def score(x,z,t,y):
 flags=group(t)
 # batch all masks in the fiber sharing innovations
 X=np.repeat(x,len(flags),axis=0)
 b,F,H=mix_front(X)
 r=np.zeros(len(X))
 a=np.zeros((4,len(X)))
 for j in range(112):
  take=flags[:,j]
  u=np.broadcast_to(np.sqrt(2*d)*z[j],X.shape)
  Y=X+d*b+u
  c,G,J=mix_front(Y)
  v=X-Y-d*c
  A=H-J+(dot(u,u)-dot(v,v))/(4*d)
  with np.errstate(divide='ignore'):
   r+=np.where(take,np.minimum(0,A),np.log(-np.expm1(np.minimum(0,A))))
  if j<64:
   a[0]+=g*dot(F,u)/2
   a[1]+=g*g*d*dot(F,F)/4
  if j>=48:
   a[2]+=g*np.where(take,dot(G,v),dot(F,u))/2
   a[3]+=g*g*d*np.where(take,dot(G,G),dot(F,F))/4
  for w,q in [(X,Y),(b,c),(F,G),(H,J)]:
   w[take]=q[take]
  if j+1 in FR:r-=(abs(X[(slice(None),*ix)]-y[FR.index(j+1)])**2/anchor['var']).sum(1)
 assert np.isfinite(r[0])
 return np.column_stack([flags,r,a.T])
FR=list(FR)
for k,(X,Z,U,film,S) in enumerate(paths):
 states,prop,flags=get(X,Z,U)
 for i in range(4):
  idx=4*k+i
  out=here/f'cell{idx}.npz'
  if out.exists():continue
  mat=score(X[i:i+1],Z[:,i],flags[:,i],anchor['y'][idx])
  assert np.max(abs(mat[0,-4:]-anchor['stats'][idx]*[.02,.0002,.02,.0002]))<1e-10
  np.savez_compressed(out,data=mat)
  print(idx,len(mat),np.isfinite(mat[:,-5]).sum(),flush=True)
