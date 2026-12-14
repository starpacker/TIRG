from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research294/third.py').read_text().split('src2=code')[0])
diag=18*np.bincount(ii,weights=coeff**2)
print(np.linalg.norm(diag)/np.sqrt(2),diag.sum())
load=lambda x:np.load(root/x)
a=load('research298/data.npy')[2]**.5
b=load('research296/low.npy')[:,1]
w,x,y=load('research295/data.npy').T
d=.004188430
t=d+w
A=load('research293/data.npy')[:,3]**.5
err=(np.sqrt(3)*a*w+np.sqrt(6)*b*x+np.sqrt(10)*t*y+
    (3*w*(2*d+w)+4*x*x+5*y*y)/np.sqrt(2)+np.linalg.norm(diag)/np.sqrt(2))
cost=err*A
change=load('research300/data.npy')[:,:5].sum(1)
np.save(root/'research300/cost.npy',err)
for arr in [cost,change]:
 print(arr.mean(),np.mean(arr**2)**.5,np.quantile(arr,[.1,.5,.9]))
