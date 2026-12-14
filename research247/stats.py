import numpy as np
from scipy.special import logsumexp
from pathlib import Path
here=Path(__file__).resolve().parent
def allweights(i):
 a=np.stack([np.loadtxt(here.parent/'research246'/f'pair{i}_{w}.txt') for w in (1,112)],1)
 return np.stack([a]+[np.load(here/f'm{i}_{k}.npy') for k in range(1,8)])
def evaluate(i):
 a=allweights(i)
 result=[]
 for w in range(2):
  for m in range(8):
   masks=[s for s in range(8) if (s&m)==s]
   r=logsumexp(a[masks,:,w,:].reshape(len(masks),2,2,2),(1,3))
   z=logsumexp(r,0)
   p=np.exp(logsumexp(r,1)-logsumexp(r))
   u=r[:,0]-r[:,1]
   h=z[0]-z[1]
   K=lambda t:t*np.tanh(t/2)
   assert abs(p@np.tanh(u/2)-np.tanh(h/2))<1e-10
   gain=p@K(u)-K(h)
   assert gain>=-1e-12
   result.append([i,w,m,p[0],1/(p@p),h,K(h),gain])
 return np.array(result)
if __name__=='__main__':
 out=np.stack([evaluate(i) for i in range(8)])
 np.savetxt(here/'summary.txt',out.reshape(-1,8))
 print(out.mean(0)[:,[1,2,4,6,7]])
 print(out[:,[7,15],6])
