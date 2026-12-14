from pathlib import Path
import numpy as np
from itertools import permutations
from math import comb
from scipy.special import logsumexp,softmax
here=Path(__file__).resolve().parent
h=here.parent/'research150'
exec((h/'check.py').read_text().split('def nu')[0].split('h=Path(__file__).resolve().parent')[1])
rho=proposal(np.ones(112))
Y=np.load(here/'aux.npy')
eta=proposal(np.ones(112))
k=np.arange(8)
def weights(both):
 def read(folder,prefix):
  r,p,q=np.stack([np.loadtxt(folder/f'{prefix}{j}.txt').reshape(8,2,3)[:,:1+both] for j in k],1).transpose(3,0,1,2)
  return logsumexp(r+np.logaddexp(p,q),axis=-1)
 return read(d,'col')-rho[:,None],read(here,'aux')-eta[:,None]
def polynomial(k):
 p=np.array([(-1.)**j*comb(k,j+1) for j in range(k)])
 q=np.convolve(p,p)
 return p,q,np.array([(-1.)**j*comb(2*k,j) for j in range(2*k+1)])
def moments(b,x,y):
 e=np.zeros((4,7,len(x)))
 E,F,G,H=e
 E[0]=1
 for t,z in zip(b,y):
  H[1:]+=t*(H[:-1]+E[:-1]*(x-z)**2)
  G[1:]+=t*(G[:-1]+2*z*F[:-1])
  F[1:]+=t*(F[:-1]+z*E[:-1])
  E[1:]+=t*E[:-1]
 e/=np.array([comb(6,j) for j in range(7)])[None,:,None]
 j=np.arange(7)[:,None]
 F/=np.maximum(1,j)
 G/=np.maximum(1,j*(j-1))
 H/=np.maximum(1,j)
 return E,F,G,H
def run(both,cap):
 L,U=weights(both)
 X=np.loadtxt(d/f'scores{both}.txt')
 out=[]
 for s in k:
  rows=k[k!=s]
  A=np.array(list(permutations(rows))).T
  w=softmax(L[rows[:,None],A].sum(0))
  for t,i in enumerate(rows):
   J=A[t]
   x=X[i,J]
   loss=-np.expm1(np.minimum(0,np.log(cap)+U[s,J]-L[i,J]))
   sel=rows!=i
   B=A[sel]
   b=np.exp(np.minimum(np.log(cap),L[i,B]-L[rows[sel,None],B]))
   E,F,G,H=moments(b,x,X[i,B])
   row=[s,i,w@loss,w@x**4]
   for order in (1,2,3):
    p,q,r=polynomial(order)
    low=2*(2*p@(F[1:1+len(p)]@(w*x))-q@(G[2:2+len(q)]@w))
    gap1=4*r@(E[:len(r)]@(w*x*x))
    gap2=4*q@(H[2:2+len(q)]@(w*loss))
    row.extend([low,gap1,gap2,low+gap1+gap2+46*row[3]])
   out.append(row)
 np.savetxt(here/f'table{both}_{cap}.txt',out)
 print(both,cap,np.mean(out,0)[2:])
if __name__=='__main__':
 for b in (0,1):
  for c in (2,4,16):run(b,c)
