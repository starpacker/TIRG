from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from itertools import combinations,permutations
from scipy.special import softmax
here=Path(__file__).resolve().parent
h=here.parent/'research150'
exec((h/'check.py').read_text().split('def run')[0].split('h=Path(__file__).resolve().parent')[1])
k=np.arange(8)
A=np.array(list(permutations(k)))
def calculate(both,adapt):
 V=np.stack([nu(j,both) if adapt else proposal(np.ones(112)) for j in k],1)
 X=np.loadtxt(d/f'scores{both}.txt')
 r,p,q=np.stack([np.loadtxt(d/f'col{i}.txt').reshape(8,2,3)[:,:1+both] for i in k],1).transpose(3,0,1,2)
 L=logsumexp(r+np.logaddexp(p,q),axis=-1)
 wt=softmax(L[k,A].sum(1))
 out=[]
 for i in k:
  B=A[:,k!=i]
  x=X[i,A[:,i]]
  a=np.exp(L[i,B]+V[k[k!=i],B]-L[k[k!=i],B])
  y=X[i,B]
  for j in (1,2,3):
   sub=np.array(list(combinations(range(7),j)))
   f=np.stack([(a[:,l]*y[:,l]).sum(1)/a[:,l].sum(1) for l in sub])
   t=f.mean(0)
   M=np.zeros((len(sub),7))
   M[np.arange(len(sub))[:,None],sub]=1
   W=(M@M.T==0).astype(float)
   z=np.sum(f*(W@f),0)/W.sum()
   mu=wt@x
   u=wt@t
   l=2*wt@(2*x*t-z)
   gap=2*(mu-u)**2
   fourth=46*wt@x**4
   out.append([i,j,mu,u,l,gap,fourth,l+gap+fourth,2*mu**2])
 out=np.array(out)
 np.savetxt(here/f'rows{both}{adapt}.txt',out)
 print(both,adapt,out.reshape(8,3,-1).mean(0)[:,4:])
for b in (0,1):
 for a0 in (0,1):calculate(b,a0)
