from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research246/test.py').read_text().split('print(ix,FR')[0])
out=root/'research247'
def residual(x,t,y,mask):
 k=np.r_[0,t.cumsum()]
 z=x.copy()
 for j in range(3):
  if mask>>j&1:
   D=1-d*(10+9*j*j)
   A=2*d/(1-D*D)*D**abs(k[:,None]-k[FR][None,:])
   q=A@np.linalg.solve(A[FR]+anchor['var'][j]*np.eye(5),y[:,j])
   z[:,1,j,0]=2*q-z[:,1,j,0]
   z[:,-1,-j,0]=z[:,1,j,0].conj()
 return z
def one(x,t,e,y):
 # e = proposal offset
 b=mix_front(x[:-1])[0]
 K=make(x,e-d*b,t)
 C=-(abs(x[(FR[:,None],*ix)]-y)**2/anchor['var']).sum()
 return np.stack([np.array(dyn(K,t,w)[3:])+C for w in (1,112)])
for k,(X,Z,U,film,S) in enumerate(paths):
 st,p,flags=get(X,Z,U)
 for i in range(4):
  idx=k*4+i
  t=flags[:,i]
  y=anchor['y'][idx]
  x=st[:,i]
  off=p[:,i]+d*mix_front(x[:-1])[0]
  for mask in range(1,8):
   name=out/f'm{idx}_{mask}.npy'
   if name.exists():continue
   z=residual(x,t,y,mask)
   assert np.max(abs(residual(z,t,y,mask)-x))<1e-12
   zr=shift(z,t,y)
   assert np.max(abs(residual(shift(x,t,y),t,y[::-1],mask)-zr))<1e-12
   # accepted targets fixed by changed state sequence, rejection offsets remain fixed
   vals=[]
   for u,yy in [(z,y),(zr,y[::-1])]:
    delta=np.where(t[:,None,None,None],np.diff(u,axis=0),off)
    vals.append(one(u,t,delta,yy))
   vals[1]=vals[1][:,[2,3,0,1]]
   np.save(name,np.stack(vals))
   print(idx,mask,flush=True)
