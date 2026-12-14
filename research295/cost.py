from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research294/third.py').read_text().split("src2=code")[0])
norm2=np.bincount(kk,weights=2*s**4*(9*(vec[ii]*vec[jj]).sum(1))**2)
op2=norm2.max()**.5
f2=norm2.sum()**.5
dm=inv(1j*ks*ft(mat.reshape(123,13,13,13))[:,None]).reshape(123,3,-1)
def cost(X):
 _,_,Y,F,_,m2=wk(X,0)
 D=inv(1j*ks*Y[:,None])
 f=ft((D**2).sum(1))
 f[:,0,0,0]+=12.744
 f0=np.linalg.norm(real(f),axis=1)
 f1=np.array([np.linalg.norm(sum((b*c.ravel())@mat.T for b,c in zip(dm.transpose(1,0,2),d))*(2*s/mat.shape[1]),2) for d in D])
 j1,j2,j3=np.sqrt(m2)
 a=f0*j3+np.sqrt(3)*(f1*j2+op2*j1)+np.sqrt(18)*f2*j3
 b=2*f1*j3+np.sqrt(6)*op2*j2
 c=np.sqrt(10)*op2*j3
 return np.stack([a,b,c],1)*(.01*h/6)
data=np.vstack([cost(x) for x in np.split(X,32)])
np.save(root/'research295/data.npy',data)
tail=np.sqrt(np.load(root/'research293/data.npy')[:,4])
print(f2,op2,np.mean(data,0))
print(np.quantile(np.linalg.norm(data,axis=1)*tail,[0,.1,.5,.9,1]))
