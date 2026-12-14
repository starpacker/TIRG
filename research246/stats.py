from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
for w in (1,112):
 x=np.stack([np.loadtxt(here/f'pair{i}_{w}.txt') for i in range(8)])
 y=np.stack([logsumexp(x[:,:,:2],2),logsumexp(x[:,:,2:],2)],2)
 t=y[:,:,0]-y[:,:,1]
 u=logsumexp(y[:, :,0],1)-logsumexp(y[:,:,1],1)
 a=logsumexp(x,2)
 p=np.exp(a-logsumexp(a,1)[:,None])
 assert np.max(abs(np.tanh(t/2).__mul__(p).sum(1)-np.tanh(u/2)))<1e-10
 K=lambda l:l*np.tanh(l/2)
 gain=(p*K(t)).sum(1)-K(u)
 assert np.min(gain)>-1e-10
 r=np.c_[p[:,0],t,u,K(t[:,0]),K(u),gain]
 np.savetxt(here/f'summary{w}.txt',r)
 print(w,r.mean(0))
 print(r[:,5])
