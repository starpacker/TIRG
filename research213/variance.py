from pathlib import Path
import numpy as np
from scipy.special import logsumexp,softmax
from itertools import permutations
home=Path(__file__).resolve().parent
def read(i,j):
 d=home.parent
 return np.loadtxt(d/'research149'/f'col{i}.txt' if j==0 else (d/'research208' if j<8 else home)/f'col{i}_{j}.txt').reshape(8,2,3)
def calc(n,both):
 a=np.array([[read(i,j) for j in range(n)] for i in range(8)])
 r,p,q=a[:,:,:,:1+both,:].transpose(4,2,0,1,3)
 z=logsumexp(np.stack([r+p,r+q],-1).reshape(8,8,n//8,8,1+both,2),axis=(3,4))
 m=logsumexp(z,axis=(2,3))
 x=np.tanh((z[:,:,:,0]-z[:,:,:,1])/2)
 v=np.exp(np.logaddexp(z[:,:,:,0],z[:,:,:,1])-m[:,:,None])
 X=(v*x).sum(2)
 k=np.arange(8)
 a=np.array(list(permutations(k)))
 wt=softmax(m[k,a].sum(1))
 W=np.stack([np.bincount(a[:,i],wt,minlength=8) for i in k])
 assert np.max(abs(W.sum(0)-1))<1e-11
 vec=(W[:,:,None]*v).sum(1)
 t=(W[:,:,None]*v*x).sum(1)/vec
 b=(W*X).sum(1)
 assert np.max(abs((vec*t).sum(1)-b))<1e-13
 first=2*b*b
 row=2*(vec*(t-b[:,None])**2).sum(1)
 col=2*(W*(X-b[:,None])**2).sum(1)
 all=2*(W[:,:,None]*v*(x-b[:,None,None])**2).sum((1,2))
 assert min((all-col).min(),(all-row).min())>-1e-15
 print(n,both,*map(np.mean,[first,row,col,all,all-col,all-row]))
 np.savetxt(home/f'coset{n}_{both}.txt',np.column_stack((b,first,row,col,all,vec,t)))
if __name__=='__main__':
 import sys
 for n in map(int,sys.argv[1:]):
  for b in (0,1):calc(n,b)
