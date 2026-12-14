from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research298/mean.py').read_text().split('def mean')[0])
exec('basis='+ (root/'research292/hess.py').read_text().split('basis=')[1].split('src2=code')[0])
code2=code[:code.index('  out.append')]+"""
  out.append(J@B[j].T)
 return np.array(out)
"""
exec(code2)
def correction(x,r):
 G=q*x+ft(inv(x)**3/6)
 y=x-h*G
 D=inv(1j*ks*y[:,None])
 f=ft((D**2).sum(1))
 f[:,0,0,0]+=12.744
 g=grad(x,y,0)
 u=-real((1j*ks*ft(2*D*inv(f)[:,None])).sum(1))+d1*real(y)
 A=solve(x,192)
 out=[]
 for a,b,c,e,j,l in zip(x,y,g,u,A,r):
  M=hess(a,b)
  W=T@M@T.T
  v=np.zeros(123,complex)
  np.add.at(v,ii,3*coeff*W[jj,kk])
  z=T.T@v
  assert abs(z.imag).max()<1e-12
  out.append([j@(l*c),j@(M@c),j@z.real,-2e-7*s*(j@e)])
 return np.array(out)
r=np.load(root/'research289/source.npy')[:,:3].sum(1)*1e-5
data=np.vstack([correction(x,y) for x,y in zip(np.split(X,32),np.split(r,32))])
np.save(root/'research299/data.npy',data)
print(np.mean(data,0),np.mean(data**2,0)**.5)
print(np.mean(data.sum(1)**2)**.5)
