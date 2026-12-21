"""A numerical proposal and its exact affine correction. Verification uses neither step."""
from field6 import E,F,C,X
import json
import numpy as np
from scipy.linalg import null_space
n=3
def setup(M):
 cols=[]; labels={}
 slices=[]
 for k in range(0,7):
  L=[(i,k-i) for i in range(k-3,4)]+([(None,k)] if 0<k<=3 else [])
  slices.append(len(L))
  for p,(i,j) in enumerate(L):
   for r,(u,v) in enumerate(L[:p+1]):
    h=[a for a in (i,None if u is None else -u) if a is not None]
    key=min((tuple(sorted(b*sg for b in h)),tuple(sorted((j*sg,-v*sg))))for sg in (1,-1))
    scale=(4*k)**(2-len(h)) if k else 1
    weight=scale*(1 if k==0 else 2)*(1 if p==r else 2)
    if len(h)==2:value=1.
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
 for eps in np.logspace(0,-13,27):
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
  if x[-1]>1e-11 or x[-1]+eps*sum(A.shape[-1] for A in G)<0:break
 t=x[-1]
 x[-1]=0
 return t,calc(x),cols

def correct():
 t,G,cols=optimize(22.55755076535914,False)
 varcount=len(cols)
 A=[[E() for i in range(varcount+1)] for _ in range(1+max(c[3] for c in cols))]
 idx={}
 guess=[]
 for i,(k,p,r,l,w,s,v) in enumerate(cols):
  coeff=E(F(w,s))
  A[l][i]=coeff
  if s==1:orig=E(1)
  elif s==4*k:orig=E(F(str(v)).limit_denominator(200)*s)
  else:orig=C*k*k
  A[l][-1]+=coeff*orig
  idx[k,p,r]=idx[k,r,p]=i
  guess.append(E(F(round(10**10*s*G[k][p,r]),10**10)))
 vecs={0:[1,0,0,-4*X/(X+F(1,2)),0,0,1],3:[-C/(X+F(1,2)),0,0,C,1],6:[1]}
 for k,vec in vecs.items():
  for p in range(len(vec)):
   row=[E() for i in range(varcount+1)]
   for r,v in enumerate(vec):row[idx[k,p,r]]=E(1)*v
   A.append(row)
 # Reduced row echelon form in the ordered quadratic field.
 pivots=[]
 for i in range(varcount):
  q=len(pivots)
  r=next((u for u in range(q,len(A)) if A[u][i]),None)
  if r is None:continue
  pivots.append(i)
  A[q],A[r]=A[r],A[q]
  A[q]=[x/A[q][i] for x in A[q]]
  for r,row in enumerate(A):
   if r!=q and row[i]:A[r]=[x-row[i]*y for x,y in zip(row,A[q])]
 for row in A[len(pivots):]:assert not any(row)
 for row,p in zip(A,pivots):guess[p]=row[-1]-sum(x*y for i,(x,y) in enumerate(zip(row,guess)) if i!=p and x)
 return {str(k):[[guess[idx[k,p,r]].as_pair() for r in range(len(b))]for p in range(len(b))] for k,b in enumerate(G)}
if __name__=='__main__':print(json.dumps(correct(),indent=1))
