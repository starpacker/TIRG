import price,tensors,numpy as np
from pathlib import Path
root=Path(__file__).resolve().parent
A=np.load(root/'explore.npy')
p=root/'tensors.npy'
if not p.exists():
 f=tensors.prepare()
 rng=np.random.default_rng(526149154)
 P=np.array([[*f(price.gsample(rng)),.00003775] for _ in A])
 np.save(p,P)
P=np.load(p)
print(np.stack([np.mean(P,0),np.max(P,0)]))
print('max quantiles',np.quantile(A,[.95,.995],axis=0))
for x in [.04,.05,.065]:
 for a,b in [(2,2),(3,5),(4,8),(5,15),(6,25),(4,30),(6,60)]:
    y=price.rate(A,x,a,b,P=P)
    print(x,a,b,y[:,0].mean(),y[:,0].max(),(y[:,0]>.1).sum(),y[:,1].max())
