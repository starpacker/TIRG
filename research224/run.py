from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research223/run.py').read_text().rsplit('for k,(X,Z,U,film,S)',1)[0])
code=(root/'research221/cells.py').read_text()
exec(code[code.index('def group'):code.index('def score')])
def root_chart(x,z,t,y):
 z=z.copy();t=t.copy()
 weight=0
 states=[]
 X=x.copy()
 for k in range(112):
  if not t[k]:states.append(X[0].copy())
  else:X+=d*mix_front(X)[0]+np.sqrt(2*d)*z[k]
 for j in np.where(~t)[0][::-1]:
  zn,ld=change(states.pop(),z,t,j,y,True)
  weight+=ld+(dot(z,z).sum()-dot(zn,zn).sum())/2
  z=zn;t[j]=True
 return z,weight
def visit(x,z,t,y,idx):
 Z,w=root_chart(x,z,t,y)
 ref=np.load(root/f'research221/cell{idx}.npz')['data']
 flags=group(t)
 assert np.array_equal(flags,ref[:,:112])
 count=len(flags)
 X=np.repeat(x,count,axis=0)
 zz=np.broadcast_to(Z[(slice(None),*ix)],(count,112,3)).copy()
 jac=np.full(count,w)
 b,F,H=mix_front(X)
 r=np.zeros(count)
 a=np.zeros((4,count))
 for j in range(112):
  take=flags[:,j]
  for i in np.flatnonzero(~take):
   for m,q in enumerate([10,19,46]):
    f=np.ones(112-j,dtype=bool)
    u,L,R,l=chart(X[i,1,m,0],f,y,q,j,m)
    f[0]=False
    v,M,N,n=chart(X[i,1,m,0],f,y,q,j,m)
    old=zz[i,j:,m]
    new=v+M@(R@(old-u))
    jac[i]+=n-l+np.sum(abs(old)**2-abs(new)**2)
    zz[i,j:,m]=new
  eta=np.broadcast_to(Z[j],X.shape).copy()
  eta[(slice(None),*ix)]=zz[:,j]
  eta[:,-1,[0,-1,-2],0]=zz[:,j].conj()
  u=np.sqrt(2*d)*eta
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
  for p,q0 in [(X,Y),(b,c),(F,G),(H,J)]:p[take]=q0[take]
  if j+1 in FR:r-=(abs(X[(slice(None),*ix)]-y[FR.index(j+1)])**2/anchor['var']).sum(1)
 assert abs(zz[0]-z[(slice(None),*ix)]).max()<1e-10
 assert abs(jac[0])<1e-9 and abs(r[0]-ref[0,-5])<1e-8
 assert abs(w-np.loadtxt(root/f'research223/row{idx}.txt')[-1,4])<1e-8
 return np.column_stack((flags,r+jac,a.T)),jac
for k,(X,Z,U,film,S) in enumerate(paths):
 states,prop,flags=get(X,Z,U)
 for i in range(4):
  idx=k*4+i
  out=here/f'cell{idx}.npz'
  if out.exists():continue
  mat,jac=visit(X[i:i+1],Z[:,i],flags[:,i],anchor['y'][idx],idx)
  assert np.max(abs(mat[0,-4:]-anchor['stats'][idx]*[.02,.0002,.02,.0002]))<1e-9
  np.savez_compressed(out,data=mat,jac=jac)
  print(idx,np.isfinite(mat[:,-5]).sum(),flush=True)
