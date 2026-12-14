from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
def get(i):
 z=np.load(here/f'g{i}.npy')
 ans=[]
 for j,x in enumerate(z):
  for n in [1,2,4]:
   p,q=[logsumexp(x[:n,s:s+2]) for s in (0,2)]
   w=logsumexp(x[:n],1)
   t=p-q
   ans.append([i,j,n,t,t*np.tanh(t/2),np.exp(w[0]-logsumexp(w)),np.isfinite(w).sum()])
 return ans
if __name__=='__main__':
 r=np.array([get(i) for i in range(8)])
 np.savetxt(here/'stats.txt',r.reshape(-1,7))
 print(r.mean(0)[:,[1,2,4,5,6]])
 print(r[:,-1,4])
