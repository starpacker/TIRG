from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research253/run.py').read_text().split('records=[]')[0])
out=root/'research254'
def reflect(a,t,y):
 r=np.r_[0,t.cumsum()]
 q=1-d*np.array([10,19,46])
 C=2*d/(1-q*q)*q**abs(r[:,None,None]-r[None,::4,None])
 cov=C[::4]+np.eye(5)[:,:,None]*anchor['var']
 w=np.linalg.solve(cov.transpose(2,0,1),(y[::-1]-y).T[...,None])[...,0].T
 v=(C*w).sum(1)
 z=a.copy()
 z[(slice(None),*ix)]+=v
 z[:,-1,[0,-1,-2],0]+=v.conj()
 return z
def base(x,e,t,y):
 b,F,H=mix_front(x)
 a=x[:-1]
 p=x[1:].copy()
 p[~t]=a[~t]+d*b[:-1][~t]+e[~t]
 m,_,G=mix_front(p)
 u=p-a-d*b[:-1]
 v=a-p-d*m
 A=H[:-1]-G+(dot(u,u)-dot(v,v))/(4*d)
 with np.errstate(divide='ignore'):
  phi=np.where(t,np.minimum(0,A),np.log(-np.expm1(np.minimum(0,A))))
 return -H[0]-dot(u,u).sum()/(4*d)+phi.sum()-np.sum(abs(x[(slice(0,17,4),*ix)]-y)**2/anchor['var'])
records=[]
for k,(X,Z,U,film,S) in enumerate(paths):
 st,prop,flags=get(X,Z,U)
 for i in range(4):
  j=4*k+i
  st0,e,t,un=st[:,i],prop[:,i],flags[:,i],U[:,i]
  x,a,b=st0[48:65],e[48:64],t[48:64]
  y=anchor['y'][j]
  z=reflect(x,b,y)
  assert abs(reflect(z,b,y[::-1])-x).max()<1e-11
  ds=central(x,a,b)+central(z,a,b)
  log0=base(x,a,b,y)
  diff=base(z,a,b,y[::-1])-log0
  wing=[reverse(st0[:49],e[:48],t[:48],un[:48]),(e[64:]/np.sqrt(2*d),un[64:])]
  raw=np.array(S)[:,i]
  logs=np.logaddexp(raw[::2]*g,-raw[::2]*g)-np.log(2)-raw[1::2]*g*g/2
  for mode in (0,1):
   items=[]
   for j0 in (0,1):
    seed,uu=wing[j0]
    seed,J=warp(ds[j0],seed,True,mode)
    for dat in ds:
     zz,jac=warp(dat,seed,False,mode)
     items.append((dat,zz,uu,jac))
   val=evaluate(batch([q[0] for q in items]),np.stack([q[1] for q in items],axis=1),np.stack([q[2] for q in items],axis=1))
   assert np.max(abs(val[[0,5]]-logs))<1e-8
   mat=(val+np.array([q[3] for q in items])).reshape(2,4)
   joint=np.logaddexp(mat[:,:2],diff+mat[:,[3,2]])
   ell=joint[:,0]-joint[:,1]
   cost=ell*np.tanh(ell/2)
   prob=np.exp(logs-logsumexp(logs))
   records.append([j,mode,diff,*mat.ravel(),*ell,*cost,prob@cost])
   print(j,mode,diff,prob@cost,flush=True)
  np.savetxt(out/'raw.txt',records)
print(np.array(records)[:,-1].reshape(8,2).mean(0))
