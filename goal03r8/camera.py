"""Stationary Wick witnesses. All five single-curl sources and reference covariance."""
from visible import possible,P,q,root,here8
from stencil import weights
import numpy as np
import itertools as it
from functools import reduce
import inspect,trees
v=np.load(root/'out/steady/anchor.npz')['var']
measure={p:i for i,p in enumerate(((1,0,0),(1,1,0),(1,2,0)))}
def mode(i):
 return measure[P[i] if P[i][0]>0 else P[122-i]]
def gaussian(i):
 return np.exp(-.004*q[i]*abs(np.subtract.outer(np.arange(5),np.arange(5))))/q[i]+np.eye(5)*v[mode(i)]
def channel(rows):
 # stencil indices 0,2 are the differentiated pair
 return [(i,k,j,l) for i,j,k,l in rows]
def representative(t):
 # order is frozen by mode label, with adjoint identified by real part
 a=tuple(sorted(t))
 return min(a,tuple(122-i for i in a[::-1]))
def probe(words):
 out={}
 for t in channel(words):
  k=representative(t)
  terms=[]
  W=weights(0,2,None,'hidden').reshape((5,)*4)/(.08*(q[t[0]]-q[t[2]]))
  for order in it.permutations(range(4)):
   z=tuple(t[i] for i in order)
   if z==k or tuple(122-i for i in z)==k:terms.append(W.transpose(order))
  assert terms
  out[k]=out.get(k,0)+np.mean(terms,axis=0).ravel()/len(words)
 return out
def calc(k,shift=0,spacing=.004):
 # Extend the OU connected-tree integrals to conjugate legs. Omit out-of-band
 # internal lines, use removable zero-rate limit for the time integral.
 source=inspect.getsource(trees.calc)
 source=source.replace('assert (p@p)<=9','if (p@p)>9:continue')
 source=source.replace('np.expm1(h*x)/x','np.expm1(h*x)/np.where(x==0,1,x)+h*(x==0)')
 source=source.replace('w=lambda j,k:-9*(j@k)','w=lambda j,k:-9*(j@k)-shift/2')
 env=dict(vars(trees),shift=shift,h=spacing,xyz=np.array([P[i] for i in k]))
 exec(source,env)
 return env['calc'](q[61],True).reshape(2,-1).T
def check():
 groups=possible()
 data=np.load(here8/'visible.npz')
 assert np.array_equal(sorted(groups),data['tri'])
 probes=[probe(groups[k]) for k in sorted(groups)]
 G=np.zeros((5,5));T=np.zeros((5,2))
 for key in sorted(set.union(*[set(d) for d in probes])):
  W=np.array([d.get(key,np.zeros(625)) for d in probes])
  assert abs(W+W[:,::-1]).max()<1e-13
  # E Re(P) Re(P') = 1/2 Re E[P(P'+conj P')]. Only cross contractions survive.
  C=reduce(np.kron,[gaussian(i) for i in key])
  R=W@C
  for order in it.permutations(range(4)):
   z=tuple(key[j] for j in order)
   if z==key or tuple(122-i for i in z)==key:
    G+=R@W.reshape((5,)*5).transpose((0,)+tuple(j+1 for j in order)).reshape(5,-1).T/2
  T+=W@calc(key)
  print('camera monomial',key,'nonzero groups',np.where(abs(W).sum(1)>0)[0])
 assert np.linalg.eigvalsh(G).min()>0
 assert np.isfinite(T).all()
 diag=np.sqrt(G.diagonal())
 print('noise sd',diag,'stationary g^2 and gp columns',T)
 y=data['y']*.004**2
 print('projected midpoint proxy',2*y**2/G.diagonal())
 direction=np.load(here8/'joint.npz')['direction']
 L=np.linalg.cholesky(G)
 for a in [direction,np.linalg.solve(G,y)]:
  print('relative direction',a/max(abs(a)),'camera proxy',2*(a@y)**2/(a@G@a))
 M=np.linalg.solve(L,T)
 print('white cosine',M[:,0]@M[:,1]/np.prod(np.linalg.norm(M,axis=0)),'singular values',np.linalg.svd(M,compute_uv=False))
 np.savez(here8/'camera.npz',G=G,T=T)
if __name__=='__main__':check()
