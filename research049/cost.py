from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research047/run.py').read_text().split('from scipy.fft')[0])
from parity_reference import fft,ifft,dot
def load(path):return np.loadtxt(root/path,delimiter=',')
raw=load('research049/raw.csv')
W=load('research049/weights.csv')
lower=load('research048/direct.csv')
hist=2.28/2.68*(1-.99732**np.arange(64))
out=[]
for i,j,x in rows:
 X=x[None]
 F=mix_front(X)[1]
 e=np.zeros_like(X);e[:,0,0,0]=1
 co=[.02*F-2.28*e,1.68*e-fft(ifft(X)**2)/2,-X/2,-e/6]
 gram=np.array([[dot(u,v)[0] for v in co] for u in co])
 for s in (-1,1):
  h=raw[len(out)]
  assert np.all(h[:3]==[i,j,s])
  M=W@h[4:10]+h[3]
  T=W@h[10:]+h[3]
  p=lower[2*len(out):2*len(out)+2]
  assert np.all(p[:,:3]==h[:3])
  l=p[1,-1];z=min(p[:,-1])
  A=np.stack([s+0*hist,s*hist,hist**2,s*hist**3],axis=1)
  t2=.0005*np.sum(A*(A@gram),axis=1)
  chi=np.sqrt(np.expm1(t2))
  b=np.sqrt(np.expm1(t2)-t2+.0005*hist**4*gram[2,2])
  K=M*M/2+(z+M)*np.log1p(M/z)-M
  D=K+chi*M+T*np.log1p(M/z)
  V=M*M*(np.exp(2*np.sqrt(5*t2))+(1+np.minimum(T/l,chi/np.sqrt(l)))/z)
  out.append(K+b*np.sqrt(V)+D+2*V)
c=np.array(out).reshape(512,2,64).mean(1)
np.savetxt(here/'cost.csv',c,delimiter=',')
print('max clock times 64',np.quantile(64*c.max(1),[0,.5,.95,1]),64*c.max(1).mean())
print('prefix envelope sum',np.maximum.accumulate(c,1).sum(1).mean())
print('by movie',np.maximum.accumulate(c,1).sum(1).reshape(8,64).mean(1))
