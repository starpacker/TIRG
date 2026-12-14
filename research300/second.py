from pathlib import Path
root=Path(__file__).resolve().parents[1]
source=(root/'research299/first.py').read_text()
exec(source.split('def correction')[0])
exec(code2.replace('  out.append(J@B[j].T)','''  t=-z*l/d
  W=w*A
  two=(t.T@(W[:,None]*t)).real+np.diag((W@(1/d-1)).real)
  out.append(B[j]@two@B[j].T)'''))
def second(x,r):
 G=q*x+ft(inv(x)**3/6)
 y=x-h*G
 D=inv(1j*ks*y[:,None])
 f=ft((D**2).sum(1))
 f[:,0,0,0]+=12.744
 g=grad(x,y,0)
 forward=.01*s*real(ft((inv(1j*ks*x[:,None])**2).sum(1)))
 A=solve(x,192)
 out=[]
 for a,b,c,u,j,l,d0,f0 in zip(x,y,g,forward,A,r,D,inv(f)):
  M=hess(a,b)
  P=2*sum((t*v.ravel())@mat.T for t,v in zip(dm.transpose(1,0,2),d0))/mat.shape[1]
  N=P@P.T+np.diag(d1)+2*sum((t*f0.ravel())@t.T for t in dm.transpose(1,0,2))/mat.shape[1]
  V=np.zeros((123,123),complex)
  np.add.at(V,(ii,jj),6*coeff*(T@c)[kk])
  W=T.T@V@T
  assert abs(W.imag).max()<1e-12
  mats=[np.outer(c,c)-np.outer(u,u),l*M,M@M,W.real,-2e-7*s*s*N]
  out.append([.5*(j*z).sum() for z in mats]+[np.linalg.norm(sum(mats))/np.sqrt(2)])
 return np.array(out)
r=np.load(root/'research289/source.npy')[:,:3].sum(1)*1e-5
data=np.vstack([second(x,y) for x,y in zip(np.split(X,32),np.split(r,32))])
np.save(root/'research300/data.npy',data)
print(np.mean(data,0),np.mean(data**2,0)**.5)
print(np.mean(data[:,:5].sum(1)**2)**.5)
