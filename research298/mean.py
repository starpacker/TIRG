from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research295/cost.py').read_text().split("def cost")[0])
d1=np.bincount(ii,weights=4*s**2*(9*(vec[ii]*vec[jj]).sum(1))**2)
def mean(X):
 G=q*X+ft(inv(X)**3/6)
 Y=X-h*G
 D=inv(1j*ks*Y[:,None])
 f=ft((D**2).sum(1))
 f[:,0,0,0]+=12.744
 y=real(Y)
 j=(y*y)@d1
 if len(X)<9:
  exact=np.array([np.linalg.norm(sum((b*c.ravel())@mat.T for b,c in zip(dm.transpose(1,0,2),d))*(2*s/mat.shape[1]))**2 for d in D])
  assert abs(j-exact).max()<1e-9
 return np.stack([(grad(X,Y,0)**2).sum(1),2e-7*((real(f)**2).sum(1)+j+f2*f2)],1)
a,b=np.vstack([mean(x) for x in np.split(X,64)]).T
r=np.load(root/'research289/source.npy')[:,:3].sum(1)*1e-5
v=np.load(root/'research296/low.npy')[:,1]
w=np.load(root/'research295/data.npy')
d=.004188430
m=(r*r+a+v*v+d*d-b)/2
cost=(w*w).sum(1)/2+w[:,0]*d+2e-12
np.save(root/'research298/data.npy',[m,cost,a,b])
for x in [a,b,a-b,v*v,r*r,m,cost]:
 print(x.mean(),np.linalg.norm(x)/len(x)**.5)
print(sum(m>cost),sum(m< -cost))
