import numpy as np
from pathlib import Path
from scipy.special import softmax
d=np.load(Path(__file__).with_name('weights.npz'))
R,V,L,M,T,B=d['data'].transpose(2,0,1)
h=d['obs'][:,None]
x=d['phase']
sign=np.rint((x[:,0]*x[:,2]*x[:,1].conj()**2).real)
p=np.cosh(L)*np.exp(-M)
q=np.cosh(T)*np.exp(-B)
r=softmax(R,axis=1)
w=r*(p+q)
w/=w.sum(1)[:,None]
s=(p-q)/(p+q)
f=h*sign
for z in [R,V]:
 a=softmax(z,axis=1)
 u=(a*f*(p-q)).sum(1)/(a*(p+q)).sum(1)
 assert max(abs(u-(w*s*f).sum(1)))<1e-10
out=np.stack([np.isfinite(R).sum(1),1/(w*w).sum(1),s[:,0]*h[:,0],(r*f*(p-q)).sum(1)/2,(w*s*f).sum(1), (w*sign).sum(1),(w*s).sum(1)],1)
print(out)
print('rms',np.sqrt((out[:,2:5]**2).mean(0)))
print('full score square',np.mean((w*s*s).sum(1)),'projected',np.mean((w*s*sign).sum(1)**2))
