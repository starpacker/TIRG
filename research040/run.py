from pathlib import Path
prior=Path(__file__).resolve().parents[1]/'research037'
exec((prior/'residual.py').read_text().rsplit('exec(source)',1)[0])
source=source.replace(' m=x+d*V',''' baseline=mix_front(x)[0]
 move=d*(V-baseline)
 m=x+d*baseline''').replace(' A=a[:,None,None,None]',' A=0;offset=0').replace(' B=b[:,None,None,None]',' B=ifft(move); QB=ifft(freq*move)').replace('=B+B**3/6','=QB+B**3/6')
assert source.count('=QB+B**3/6')==2
source=source.replace("'residual.csv'","'direction.csv'")
source=source.split('print(np.quantile')[0]
exec(source)
p=np.loadtxt(prior/'residual.csv',delimiter=',')
f=np.loadtxt(prior.parent/'research039/rows.csv',delimiter=',')
assert (p[:,:3]==w[:,:3]).all() and (f[:,:3]==w[:,:3]).all()
M=p[:,-4]
z=np.minimum(p[:,-3],p[:,-2])
l=p[:,-2]
t=f[:,3]
chi=np.sqrt(np.expm1(t*t))
gap=np.minimum(w[:,-4],chi*np.sqrt(l)) # only valid as relative bound when divided by l
D=f[:,4]+chi*M+w[:,-4]*np.log1p(M/z)
V=M*M*(np.exp(2*np.sqrt(5)*t)+(1+gap/l)/z)
out=np.stack([w[:,0],w[:,1],w[:,2],w[:,-4],D,np.minimum(D,f[:,5]),V],axis=1)
np.savetxt(here/'cost.csv',out,delimiter=',')
print('improved',sum(D<f[:,5]),sum(V<f[:,6]))
for j in range(8):print(j,out[out[:,0]==j,3:].sum(axis=0)/2)
