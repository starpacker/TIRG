from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research291/gate.py').read_text().split('exec(code)')[0].replace(' L=G+',' L=(X-Y)/h+'))
basis=ft(mat.reshape(123,13,13,13))
dm=inv(1j*ks*basis[:,None]).reshape(123,3,-1)
cm=inv(conv.conj()*1j*ks*basis[:,None]).reshape(123,3,-1)
def hess(x,y):
 m=inv(y)
 D=inv(1j*ks*y)
 fb=ft((D**2).sum(0))
 fb[0,0,0]+=2*h*((q-1)*n).sum()
 L=inv(x-y+h*((q+.123)*y+ft(m**3/6)))
 def prod(A,c,B):return (A*c.ravel())@B.T/mat.shape[1]
 H=sum(prod(a,L,a) for a in dm.transpose(1,0,2))
 R=sum(prod(a,d,mat) for a,d in zip(dm.transpose(1,0,2),D))
 J=np.diag(h*(Q+.123)-1)+h*prod(mat,m*m/2,mat)
 H+=2*R@J
 H+=h*prod(mat,inv(fb)*m/2+inv((conv.conj()*ft(D)).sum(0)),mat)
 H+=2*h*sum(prod(a,m,mat) for a in cm.transpose(1,0,2))
 return .01*s*s*(H+H.T)
src2=code.replace('  out.append','''  HH=B[j].T@hess(X[j],Y[j])@B[j]
  st=-z*l/d
  diag=(1/d-1)@np.diag(HH)
  corr=.5*(w*A)@(diag+((st@HH)*st).sum(1))
  out.append''').replace('np.linalg.norm(J)','corr.real')
exec(src2)
if __name__=='__main__':
 for v in [X[10:14],X[20:24]]:
  x=X[:4]
  Y=x-h*(q*x+ft(inv(x)**3/6))
  e=1e-4
  g=(grad(x,Y+s*e*v,0)-grad(x,Y-s*e*v,0))/(2*e)
  err=max(abs(row-hess(a,b)@c).max() for row,a,b,c in zip(g,x,Y,real(v)))
  print(err,flush=True)
  assert err<1e-9
 data=np.vstack([solve(x,192) for x in np.split(X,32)])
 np.save(root/'research292/data.npy',data)
 print(abs(data[:4]-solve(X[:4],384)).max(0))
 a,b,c,d=data.T
 for t in [b,d,b+d]:
  print(np.mean(t*t)**.5,np.mean(t**4)**.25,np.corrcoef(b,t)[0,1])
