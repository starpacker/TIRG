import numpy as np
from itertools import combinations, permutations
from pathlib import Path
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
h=here.parent/'research150'
exec((h/'check.py').read_text().split('def run')[0].split('h=Path(__file__).resolve().parent')[1])
k=np.arange(8)
g=list(combinations(k,3))
idx={v:i for i,v in enumerate(g)}
u=np.array(g)
pairs=[[idx[x],idx[y],int(next(iter(set(k)-set(x)-set(y)-{j}))) ] for j in k for x in combinations(k[k!=j],3) for y in combinations(sorted(set(k)-set(x)-{j}),3)]
pairs=np.array(pairs).reshape(8,140,3)
for both in [0,1]:
 r,p,q=np.stack([np.loadtxt(d/f'col{i}.txt').reshape(8,2,3)[:,:1+both] for i in k],1).transpose(3,0,1,2)
 lp=logsumexp(r+p,axis=2);lq=logsumexp(r+q,axis=2)
 L=np.logaddexp(lp,lq)
 X=np.tanh((lp-lq)/2)
 L-=L.max(axis=0)
 K=np.exp(L-L.max(axis=1,keepdims=True))
 for adapt in [0,1]:
  V=np.stack([nu(j,both) if adapt else proposal(np.ones(112)) for j in k],1)
  ref=np.loadtxt(here/f'jack{both}{adapt}.txt').reshape(8,4,-1)
  err=[]
  for i in k:
   D=np.zeros((56,56))
   F=np.zeros((4,56,56))
   for a0 in permutations(range(3)):
    J=u[:,a0][None,:,:]
    U=u[:,None,:]
    w=K[U,J].prod(2)
    scores=X[i,J]
    t=V[U,J]-L[U,J]+L[i,J]
    def ave(ids):
     R=t[:,:,ids]
     return (np.exp(R-logsumexp(R,axis=2,keepdims=True))*scores[:,:,ids]).sum(2)
    b=scores.mean(2);c=sum(ave(list(z)) for z in combinations(range(3),2))/3
    e=ave([0,1,2])
    D+=w
    F+=np.stack([e,3*e-2*c,4.5*e-4*c+.5*b,2*e-b])*w
   F/=D
   aa,b,m=pairs[i].T
   L0=np.zeros(4);t0=np.zeros(4);x0=z0=0
   for j in k:
    l,h1,o=pairs[j].T
    W=K[i,j]*K[m[:,None],o]*D[aa[:,None],l]*D[b[:,None],h1]
    x=X[i,j]
    y=F[:,aa[:,None],l];z=F[:,b[:,None],h1]
    z0+=W.sum()
    x0+=x*W.sum()
    t0+=(W*y).sum((1,2))
    L0+=(2*W*(x*(y+z)-y*z)).sum((1,2))
   err.append(np.max(abs(np.stack([x0*np.ones(4),t0,L0],1)/z0-ref[i,:,2:5])))
  print(both,adapt,max(err),flush=True)
  assert max(err)<1e-12
