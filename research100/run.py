from pathlib import Path
from itertools import permutations,product
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
root=here.parent
exec((root/'research020/reflect.py').read_text().split('sign=np.array')[0])
from parity_reference import W
print('array',paths[0][0].shape, W.shape,ix,flush=True)
mask=np.zeros(W.shape,bool)
mask[ix]=True
mask[tuple(-i for i in ix)]=True
assert mask.sum()==6
def house(F,e):
 v=np.where(mask,0,F)
 v[:,0,0,0]+=np.sqrt(dot(v,v))
 return e-(2*dot(e,v)/np.maximum(dot(v,v),1e-300))[:,None,None,None]*v
std=np.sqrt(2*d)
C=np.zeros((N,3))
for i,(l,r) in enumerate([(0,48),(48,64),(64,112)]):C[l:r,i]=1/np.sqrt(r-l)
P=np.stack([np.eye(3)[list(i)]*np.array(s) for i in permutations(range(3)) for s in product([1,-1],repeat=3)])
for group,(X0,Z,U,film,S) in enumerate(paths):
 X=X0.copy()
 saved=[]
 for j in range(N):
  b,F,H=mix_front(X)
  e=std*Z[j]
  y=X+d*b+e
  c,G,J=mix_front(y)
  back=X-y-d*c
  A=H-J+(dot(e,e)-dot(back,back))/(4*d)
  take=U[j]<np.minimum(A,0)
  saved.append((np.where(mask,y,house(F,e)),take))
  X=np.where(take[:,None,None,None],y,X)
 alpha=np.array([r[:,0,0,0].real for r,t in saved])
 dif=np.einsum('ji,gik,kb->jbg',C,P-np.eye(3),C.T@alpha)
 for obs in range(4):
  X=np.repeat(X0[obs:obs+1],len(P),axis=0)
  R=L=M=T=B=0
  for j,(r,t) in enumerate(saved):
   b,F,H=mix_front(X)
   a=np.repeat(r[obs:obs+1],len(P),axis=0)
   a[:,0,0,0]+=dif[j,obs]
   y=np.where(mask,a,X+d*b+house(F,a))
   e=y-X-d*b
   c,G,J=mix_front(y)
   back=X-y-d*c
   A=H-J+(dot(e,e)-dot(back,back))/(4*d)
   with np.errstate(divide='ignore'):
    flag=np.minimum(A,0) if t[obs] else np.log(-np.expm1(np.minimum(A,0)))
   R=R-dot(mask*e,e)/(4*d)+flag
   if j<64:
    L=L+.01*dot(e,F)
    M=M+1e-7*dot(F,F)
   if j>=48:
    T=T+.01*(dot(back,G) if t[obs] else dot(e,F))
    B=B+1e-7*(dot(G,G) if t[obs] else dot(F,F))
   if t[obs]:X=y
  scores=np.stack([R,L,M,T,B],1)
  assert np.max(abs(scores[0,1:]-base['stats'][4*group+obs]*[.02,.0002,.02,.0002]))<1e-9
  assert not np.isnan(scores).any()
  np.savetxt(here/('film%d.txt'%(4*group+obs)),scores)
  def logs(a):return np.logaddexp(a,-a)-np.log(2.)
  def K(z):return z*np.tanh(z/2)
  p=R+logs(L)-M
  q=R+logs(T)-B
  print(4*group+obs,np.isfinite(R).sum(),K(p[0]-q[0]),K(logsumexp(p)-logsumexp(q)),flush=True)
