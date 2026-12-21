import numpy as np
from scipy.linalg import null_space
n=4
weights=[.6138,.6057,.6234,.7068,.8351,.9586,1.0373,1.5686,2.0454]
def setup(M):
 cols=[]; labels={}
 slices=[]
 for k in range(0,2*n+1):
  L=[(i,k-i) for i in range(k-n,n+1)]+([(None,k)] if 0<k<=n else [])
  slices.append(len(L))
  for p,(i,j) in enumerate(L):
   for r,(u,v) in enumerate(L[:p+1]):
    h=[a for a in (i,None if u is None else -u) if a is not None]
    key=min((tuple(sorted(b*sg for b in h)),tuple(sorted((j*sg,-v*sg))))for sg in (1,-1))
    scale=(4*k)**(2-len(h)) if k else 1
    weight=scale*(1 if k==0 else 2)*(1 if p==r else 2)
    if len(h)==2:value=weights[k]
    elif len(h)==0:value=M*k*k
    else:value=-h[0]**2*(1 if 0 in (j,v) else .5)
    cols.append((k,p,r,labels.setdefault(key,len(labels)),weight,scale,value/scale))
 C=np.zeros((len(labels),len(cols)))
 for i,(_,_,_,a,b,_,_) in enumerate(cols):C[a,i]=b
 T=null_space(C)
 d=len(T.T)
 G=[np.zeros((d+2,q,q)) for q in slices]
 for i,(k,p,r,l,w,s,v) in enumerate(cols):
  G[k][:-2,p,r]=G[k][:-2,r,p]=T[i,:]
  G[k][-2,p,r]=G[k][-2,r,p]=-(p==r)
  G[k][-1,p,r]=G[k][-1,r,p]=v
 return G,cols
def optimize(M,verbose=True):
 G,cols=setup(M)
 d=len(G[0])-1
 def calc(x):return [A[-1]+np.einsum('ijk,i->jk',A[:-1],x) for A in G]
 x=np.zeros(d)
 x[-1]=min(np.min(np.linalg.eigvalsh(B))for B in calc(x))-1
 for eps in np.logspace(0,-11,23):
  for j in range(50):
   mats=calc(x)
   P=[np.linalg.inv(B) for B in mats]
   grad=np.zeros(d)
   hess=np.zeros((d,d))
   grad[-1]=1/eps
   for A,B in zip(G,P):
    J=B@A[:-1]
    grad+=np.trace(J,axis1=1,axis2=2)
    hess+=J.reshape(d,-1)@J.swapaxes(1,2).reshape(d,-1).T
   st=np.linalg.solve(hess,grad)
   if grad@st<1e-10:break
   eig=np.concatenate([np.linalg.eigvals(B@np.einsum('ijk,i->jk',A[:-1],st)).real for A,B in zip(G,P)])
   a=min(1,-.995/min(eig)) if min(eig)<0 else 1
   while np.sum(np.log1p(a*eig))+a*st[-1]/eps<.005*a*(grad@st):a*=.5
   if a<1e-10:break
   x+=a*st
  if verbose:print(M,eps,j,x[-1],flush=True)
  if x[-1]>1e-10 or x[-1]+eps*sum(A.shape[-1] for A in G)<0:break
 t=x[-1]
 x[-1]=0
 return t,calc(x),cols

import json
from fractions import Fraction as F
def create():
 t,G,cols=optimize(30.675,False)
 assert t>0
 out=[[[None]*len(y) for x in y] for y in G]
 adj={}; slots={}
 for k,p,r,l,w,s,v in cols:
  y=F(round(10**11*s*G[k][p,r]),10**11)
  out[k][p][r]=out[k][r][p]=y
  w=F(w,s)
  goal=F(str(v)).limit_denominator(100000)*s
  adj[l]=adj.get(l,F())+(goal-y)*w
  slots[l]=(k,p,r,w)
 for l,(k,p,r,w) in slots.items():
  out[k][p][r]=out[k][r][p]=out[k][p][r]+adj[l]/w
 return [[[str(x) for x in row]for row in y] for y in out]
if __name__=='__main__':print(json.dumps(create(),indent=1))
