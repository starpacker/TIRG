from pathlib import Path
import numpy as np
from itertools import permutations
from scipy.special import logsumexp
from math import factorial
here=Path(__file__).resolve().parent
exec((here.parent/'research103/check.py').read_text().split('def density')[0])
ref=np.loadtxt(here.parent/'research139/table.txt')
rep=np.loadtxt(here.parent/'research140/table.txt')
def match(n,both):
 a=np.stack([np.loadtxt(here/f'col{i}.txt').reshape(8,2,3)[:n] for i in range(n)],axis=1)
 r,p,q=a.transpose(3,0,1,2)
 k=np.arange(n)
 assert np.max(abs(p[k,k,0]-q[k,k,0]-ref[:n,6]))<1e-9
 if not both:r,p,q=[v[:,:,:1] for v in (r,p,q)]
 P=logsumexp(r+p,axis=-1)
 Q=logsumexp(r+q,axis=-1)
 z=P-Q
 assert np.max(abs(z[k,k]-(rep if both else ref)[:n,-2]))<1e-9
 L=np.logaddexp(P,Q)
 A=np.array(list(permutations(range(n))))
 s=L[k,A].sum(1)
 w=np.exp(s-logsumexp(s))
 M=np.array([np.bincount(a,weights=w,minlength=n) for a in A.T])
 assert np.max(abs(M.sum(0)-1))<1e-10 and np.max(abs(M.sum(1)-1))<1e-10
 X=np.tanh(z/2)
 x=(M*X).sum(1)
 U=f[:n]*1e-5
 lower=2*U*np.arctanh(U)+(2*np.arctanh(U)+2*U/(1-U*U))*(x-U)
 K=2*x*np.arctanh(x)
 before=(M*X*z).sum(1)
 assert np.all(before+1e-15>=K)
 if n==8:
  np.savetxt(here/f'posterior{int(both)}.txt',M)
  np.savetxt(here/f'scores{int(both)}.txt',X)
  np.savetxt(here/f'rows{int(both)}.txt',np.c_[x,K,before,lower,1/(M*M).sum(1)])
 print(n,both,'ESS',1/(w@w),'of',factorial(n),'effective columns',np.mean(1/(M*M).sum(1)),'orbital',before.mean(),'central',K.mean(),'tangent',lower.mean())
if __name__=='__main__':
 for i in range(1,9):
  if not (here/f'col{i-1}.txt').exists():break
  for b in [False,True]:match(i,b)
