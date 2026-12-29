import sys
prefix="D"+sys.argv[1]
"""Deterministic Galerkin diagnostic. This is not an interval enclosure."""
from itertools import permutations,product
from functools import lru_cache
import numpy as np
from scipy.sparse import csc_matrix,diags,bmat
from scipy.sparse.linalg import expm_multiply
modes=[v for v in product(range(-3,4),repeat=3)if sum(x*x for x in v)<=9]
idx={v:i for i,v in enumerate(modes)}
cost=np.array([9*sum(t*t for t in v)+2.67 for v in modes])
trans=np.array([[idx[tuple(v[i]*s for i,s in zip(p,r))] for v in modes]
                for p in permutations(range(3)) for r in product([-1,1],repeat=3)])
def dec(w):
 w=int(w);t=[]
 while w:t.append(w%128-1);w//=128
 return tuple(t[::-1])
def neg(t):return tuple(122-u for u in t)
typ='u8,i4,i4,f8'
ref={dec(z):i for i,z in enumerate(np.fromfile('lo',typ)['f0'])}
dens=np.load("rows.npy")
@lru_cache(None)
def moment(t):
 if len(t)>5:return np.zeros(3)
 if not t:return dens[:,0]
 k=min(map(tuple,np.sort(trans[:,t],axis=1)))
 return dens[:,ref[k]]
def join(u,v,acc=()):
 if not u:return moment(tuple(sorted(acc+v))).copy()
 i=u[0]; w=join(u[1:],v,acc+(i,))
 for j,k in enumerate(v):
  if i+k==122:
   w+=join(u[1:],v[:j]+v[j+1:],acc)/cost[i]
 return w
words=[dec(z)for z in np.fromfile(prefix+'lo',typ)['f0']]
n=len(words);d=np.array(list(map(len,words)));e=diags((-1.)**d)
L=np.fromfile(prefix+'L',dtype='i4,i4,i8,i4,i4')
M=csc_matrix((L['f2'].astype(float)/3e15,(L['f0'],L['f1'])),shape=(n,n))
A=(M+e@M@e)*.5;B=M-A
a,b,c=[idx[v] for v in [(1,0,0),(1,1,0),(1,2,0)]]
F=tuple(sorted([122-a,b,b]));G=(c,)
# Both propagated vectors have charge c. The initial slot carries charge -c.
v=np.zeros((3*n,2));v[words.index(G),0]=1;v[words.index(F),1]=1
w=np.array([[join(neg(u),r) if r else np.zeros(3) for r in words]for u in [F,G]])
w[:,0,:]=0
def test(X):
 return np.einsum('pns,snp,p->s',w[:,:,::-1],X.reshape(3,n,2),[1,-1])
if __name__=='__main__':
 T=bmat([[A,None,None],[B,A,None],[None,B,A]],format='csr')
 def coef(X):return test(X).sum()
 print('charged dimension',n-1,'neutral dimension',len(ref))
 print('at zero, slope, curvature',*[float(coef(X))for X in [v,T@v,T@(T@v)]])
 print('lag  f(t)  f(t)/t  [density2, density1, propagation2]')
 for i,X in enumerate(expm_multiply(T,v,start=0,stop=.016,num=5)):
  if i: print(i,'%.12g %.12g'%(coef(X),coef(X)*250/i),test(X))
