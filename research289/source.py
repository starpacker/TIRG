from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
exec((root/'research274/quad.py').read_text().split('def model')[0].replace('here=Path(__file__).parent','here=root/"research274"'))
K=inv(mask.astype(float))
C=2*h*inv(1j*ks*mask)
B=ft(K*C)
J=avg(K*(C**2).sum(0))
def source(X):
 u=inv(X)
 G=q*X+ft(u**3/6)
 M=X-h*G
 m=inv(M)
 D=inv(1j*ks*M[:,None])
 F=ft((D**2).sum(1))
 F[:,0,0,0]+=2*h*((q-1)*n).sum()
 L=inv(G+q*M+ft(m**3/6+.123*m))
 T=avg(inv(F)*L)
 U=avg((D*inv(B*ft(m*m+.246)[:,None])).sum(1))
 V=avg(m)*J
 Z=F[:,0,0,0].real*avg(L)
 return np.stack([T,U,V,Z,avg(u)],1)
Y=np.vstack([source(x) for x in np.split(X,32)])
assert abs(source(-X[:4])+Y[:4]).max()<1e-8
np.save(root/'research289/source.npy',Y)
t,u,v,z,a=Y.T
r=t+u+v
norm=lambda x:np.mean(x*x)**.5
print('J',J,'rms',*[norm(x)*1e-5 for x in [r,t,u,v,z,r-z]])
for cols in [[a],[z],[z,a]]:
 P=np.stack(cols,1)
 b=np.linalg.lstsq(P,r,rcond=None)[0]
 print(b,norm(r-P@b)/norm(r))
