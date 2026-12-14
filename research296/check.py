from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research292/hess.py').read_text().split("src2=code")[0])
def norms(x):
 _,_,y,f,_,_=wk(x,0)
 return np.column_stack([np.linalg.norm(grad(x,y,f),axis=1),[np.linalg.norm(hess(a,b))/np.sqrt(2) for a,b in zip(x,y)]])
low=np.vstack([norms(x) for x in np.split(X,32)])
np.save(root/'research296/low.npy',low)
r=np.load(root/'research289/source.npy')[:,:3].sum(1)*1e-5
hi=np.load(root/'research295/data.npy').copy()
hi[:,0]+=.004188430
high=np.linalg.norm(hi,axis=1)
full=np.linalg.norm(np.column_stack([r,low,high]),axis=1)
d=np.linalg.norm(np.load(root/'research280/v.npy')[7:9],axis=0)
rem=np.load(root/'research282/result.npy')[:,0]
cost=full*rem+.5*(full+high)*d
a,b,_,_=np.load(root/'research291/data.npy').T
center=a*r+b+np.load(root/'research292/data.npy')[:,3]+np.load(root/'research294/all.npy')[:,2]
cost+=np.load(root/'research293/data.npy')[:,4]**.5*np.linalg.norm(np.load(root/'research295/data.npy'),axis=1)
np.save(root/'research296/bounds.npy',[center,cost])
for x in [*low.T,d,full*rem,center,cost]:
 print(np.mean(x*x)**.5,np.quantile(abs(x),[.1,.5,.9]))
print(sum(abs(center)>cost),np.linalg.norm(cost)/np.linalg.norm(center))
