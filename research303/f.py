from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research298/mean.py').read_text().split('def mean')[0])
def check(x):
 y=x-h*(q*x+ft(inv(x)**3/6))
 f=ft((inv(1j*ks*y[:,None])**2).sum(1))
 f[:,0,0,0]+=12.744
 return 2e-7*np.stack([(real(f)**2).sum(1),(real(y)**2)@d1],1)
data=np.vstack([check(x) for x in np.split(X,32)])
np.save(root/'research303/f.npy',data)
print(np.mean(data,0),op2,f2)
assert abs(data.sum(1)+2e-7*f2**2-np.load(root/'research298/data.npy')[3]).max()<1e-13
