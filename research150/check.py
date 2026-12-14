from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from itertools import permutations
h=Path(__file__).resolve().parent
d=h.parent/'research149'
a=np.load(h.parent/'out/steady/anchor.npz')
Y=a['y']
def proposal(flags):
 t=np.r_[0,np.cumsum(flags)][48:65:4]
 l=0
 for v,q,y in zip(a['var'],[10,19,46],Y.transpose(2,1,0)):
  r=1-.001*q
  C=.002/(1-r*r)*r**abs(t[:,None]-t)+v*np.eye(5)
  l-=np.linalg.slogdet(C)[1]+(y.conj()*np.linalg.solve(C,y)).real.sum(0)+5*np.log(2*np.pi)
 return l
def nu(j,both):
 flags=np.load(h.parent/f'research143/path{j}.npz')['flags']
 if int(np.loadtxt(h.parent/f'research143/axis{j}.txt')[1]):flags=flags[::-1]
 return np.logaddexp(proposal(flags),proposal(flags[::-1]))-np.log(2) if both else proposal(flags)
def run(both,adapt):
 n=8
 k=np.arange(n)
 V=np.stack([nu(j,both) if adapt else proposal(np.ones(112)) for j in k],1)
 X=np.loadtxt(d/f'scores{both}.txt')
 W=np.loadtxt(d/f'posterior{both}.txt')
 r,p,q=np.stack([np.loadtxt(d/f'col{i}.txt').reshape(8,2,3)[:,:1+both] for i in k],1).transpose(3,0,1,2)
 L=logsumexp(r+np.logaddexp(p,q),axis=-1)
 A=np.array(list(permutations(k)))
 logw=L[k,A].sum(1)
 pred=np.zeros_like(X)
 flows=np.zeros((n,n,n))
 for i in k:
  rows=k[k!=i]
  for j in k:
   ids=A[:,i]==j
   B=A[ids][:,rows]
   wt=logw[ids]
   z=L[rows,B].sum(1)
   assert np.ptp(wt-z)<1e-9
   t=z[:,None]+V[rows,B]-L[rows,B]+L[i,B]
   J=np.bincount(B.ravel(),weights=np.exp(t-logsumexp(t)).ravel(),minlength=n)
   pred[i,j]=J@X[i]
   flows[i,j]=J*np.exp(logsumexp(t)-logsumexp(z))*W[i,j]
  if not adapt:assert np.max(abs(flows[i]-flows[i].T))<1e-9*flows[i].max()
 b=(W*X).sum(1)
 K=lambda x:2*x*np.arctanh(x)
 u=pred.clip(-.99,.99)
 tangent=lambda u:K(u)+(2*np.arctanh(u)+2*u/(1-u*u))*(X-u)
 lower=(W*tangent(u)).sum(1)
 print(both,adapt,'upper',K(b).mean(),'lower',lower.mean(),'half',np.mean((W*tangent(u/2)).sum(1)),'rms',np.sqrt((W*u*u).sum()/8))
 np.savetxt(h/f'loo{both}{adapt}.txt',np.c_[b,K(b),lower,u])
if __name__=='__main__':
 for b in range(2):
  for c in range(2):run(b,c)
