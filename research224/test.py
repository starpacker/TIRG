from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
def evaluate(i):
 x=np.load(here/f'cell{i}.npz')['data']
 f=x[:,:112].astype(bool)
 synd=np.bitwise_xor.reduce((~f)*np.arange(1,113),axis=1)
 if len(x)>1:
  assert sorted(synd)==list(range(113))
  assert np.max(abs(f!=f[synd==0]).sum(1))==1
 else:assert synd[0]>112
 r,a,b,c,d=x[:,-5:].T
 p=np.logaddexp(a,-a)-b
 q=np.logaddexp(c,-c)-d
 w=r+np.logaddexp(p,q)
 u=np.exp(w-logsumexp(w))
 t=p-q
 s=logsumexp(r+p)-logsumexp(r+q)
 h=t*np.tanh(t/2)
 v=s*np.tanh(s/2)
 assert abs(np.tanh(s/2)-u@np.tanh(t/2))<1e-12
 assert u@h>=v-1e-12
 return [i,synd[0],len(x),np.isfinite(r).sum(),1/(u@u),u[0],h[0],v,u@h-v]
def run():
 a=np.array([evaluate(i) for i in range(8)])
 np.savetxt(here/'result.txt',a)
 print(a)
 print(a.mean(0))
if __name__=='__main__':run()
