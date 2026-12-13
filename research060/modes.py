from pathlib import Path
import numpy as np
from itertools import product
from math import exp
root=Path(__file__).resolve().parents[1]
modes=np.array([v for v in product(range(-3,4),repeat=3) if sum(t*t for t in v)<=9])
q=1+9*(modes*modes).sum(1)
lookup={tuple(x):i for i,x in enumerate(modes)}
i,j,k=np.array([(i,j,lookup[tuple(-x-y)]) for i,x in enumerate(modes) for j,y in enumerate(modes) if tuple(-x-y) in lookup]).T
zero=lookup[(0,0,0)]
assert np.all(modes[i]+modes[j]+modes[k]==0)
omega=q[i]+q[j]+q[k]
c=-9*(modes[i]*modes[j]).sum(1)*q[k]
sym=((q[i]+q[j]-q[k]-1)*q[k]+(q[j]+q[k]-q[i]-1)*q[i]+(q[k]+q[i]-q[j]-1)*q[j])/6
def tr(a,b,e):
 return ((modes[a]+modes[b]==0).all(1)&(e==zero))/q[a]
trace=tr(i,j,k)+tr(j,k,i)+tr(k,i,j)
mu=((q-1)/q).sum()
assert abs(sum(sym*trace)-mu)<1e-10
V=6*sym**2/(q[i]*q[j]*q[k])
print('triples',len(i),'mu',mu,'source norms',mu**2,V.sum())
for n in (1,16,48,64):
 a=-np.expm1(-.001*n*omega)/omega
 b=-np.expm1(-.001*n)
 print(n,'linear variance',(.02*b*mu)**2,'triad variance',.02**2*(a*a*V).sum(),'loss',(V*np.exp(-.002*n*omega)).sum())
if __name__=='__main__':
 X=np.load(root/'research051/dev.npy')
 z=np.stack([X[:,u,v,w] if w>=0 else X[:,-u,-v,-w].conj() for u,v,w in modes],axis=1)
 from scipy.fft import irfftn
 fields=irfftn(X,axes=(1,2,3),s=(13,)*3,norm='forward')
 def unpack(a):
  r=np.zeros_like(X)
  for t,(u,v,w) in enumerate(modes):
   if w>=0:r[:,u,v,w]=a[:,t]
  return irfftn(r,axes=(1,2,3),s=(13,)*3,norm='forward')
 direct=unpack(z*q)*sum(unpack(3j*z*u)**2 for u in modes.T)
 src=direct.mean((1,2,3))
 triple=(z[:,i]*z[:,j]*z[:,k]).real
 wick=triple-z[:,zero,None].real*trace
 full=wick@sym+mu*z[:,zero].real
 assert max(abs(src-full))<1e-10
 print('max error',max(abs(src-full)))
 data=[src,full,mu*z[:,zero].real]
 for n in range(65):
  a=-np.expm1(-.001*n*omega)/omega
  b=-np.expm1(-.001*n)
  data.extend([.02*b*mu*z[:,zero].real,.02*(wick@(sym*a))])
 np.savetxt(root/'research060/trial.csv',np.stack(data,1),delimiter=',')
