from pathlib import Path
import numpy as np
from scipy.special import gammaln,softmax,logsumexp
from itertools import permutations
from math import comb
here=Path(__file__).resolve().parent
h=here.parent/'research150'
exec((h/'check.py').read_text().split('def run')[0].split('h=Path(__file__).resolve().parent')[1])
n=8
k=np.arange(n)
A=np.array(list(permutations(k)))
def student(df):
 g=proposal(np.ones(112))
 t=np.r_[0,np.cumsum(np.ones(112))][48:65:4]
 norm=0
 for v,q in zip(a['var'],[10,19,46]):
  r=1-.001*q
  C=.002/(1-r*r)*r**abs(t[:,None]-t)+v*np.eye(5)
  norm-=np.linalg.slogdet(C)[1]+5*np.log(2*np.pi)
 return norm+gammaln(df/2+15)-gammaln(df/2)-15*np.log(df/2)-(df/2+15)*np.log1p(2*(norm-g)/df)
def run(both,df):
 V=np.stack([nu(j,both) for j in k],1)
 rho=student(df)
 X=np.loadtxt(d/f'scores{both}.txt')
 r,p,q=np.stack([np.loadtxt(d/f'col{i}.txt').reshape(8,2,3)[:,:1+both] for i in k],1).transpose(3,0,1,2)
 L=logsumexp(r+np.logaddexp(p,q),axis=-1)
 w=softmax(L[k,A].sum(1))
 out=[]
 for i in k:
  x=X[i,A[:,i]]
  E=np.zeros((n,len(w)))
  F=np.zeros_like(E)
  E[0]=1
  for j in k[k!=i]:
   l=A[:,j]
   b=np.exp(L[i,l]-L[j,l]+V[j,l]-rho[i])
   F[1:]+=b*(F[:-1]+E[:-1]*X[i,l])
   E[1:]+=b*E[:-1]
  c=np.array([comb(n-1,r) for r in k])
  R=(E@(w*x*x))/c
  S=(F@(w*x))/c/np.maximum(k,1)
  row=[w@x**4]
  for t in (2,4,6):
   v=np.array([(-1)**(r+1)*comb(t,r) if r else 0 for r in range(t+1)])
   lo=2*(v@S[:t+1])
   gap=2*(R[0]-v@R[:t+1])
   row.extend([lo,gap,lo+gap+46*row[0]])
  out.append(row)
 np.savetxt(here/f'rows{both}_{df}.txt',out)
 print(both,df,np.mean(out,0))
if __name__=='__main__':
 for b in (0,1):
  for df in (100,1000,10000):run(b,df)
