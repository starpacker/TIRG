from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research265'))
from edge import *
here=Path(__file__).parent
xyz=np.array(P)
rad=np.array(list(K.values()))
drive=sum(rad/q)
def canon(u):
 if not u.shape[1]:return np.zeros(len(u),dtype=np.int64)
 sc=keys[u].sum(1)
 k=sc.argmin(1)
 return np.sort(act[k[:,None],u],axis=1)@(128**np.arange(u.shape[1]))
def checked(u):
 y=np.sort(act[:,u],axis=2)
 code=y@(128**np.arange(u.shape[1]))
 score=keys[u].sum(1)
 x=canon(u)
 assert np.all((score!=score.min(1,keepdims=True))|(code.T==x[:,None]))
 fac=np.ones(len(u))
 for j in range(1,u.shape[1]):fac*=1+(u[:,:j]==u[:,j,None]).sum(1)
 return fac*(code==x).sum(0)/48
def factors(idx,u):
 n=u.shape[1]
 codes=np.concatenate([canon(np.array(a)) for a in np.array_split(u,64)])
 assert len(set(codes))==len(u)
 lut={}
 for d in range(n-4,n):
  v=[p for p in idx if len(p)==d]
  cx=canon(np.array(v,dtype=int))
  o=np.argsort(cx)
  lut[d]=cx[o],np.array([idx[p] for p in v])[o]
 def mapped(x):
  c=canon(x)
  a,i=lut[x.shape[1]]
  j=np.searchsorted(a,c)
  assert np.array_equal(a[j],c)
  return i[j]
 J=[];V=[];I=[];Cs=[];W=[]
 for block in np.array_split(np.arange(len(u)),64):
  p=u[block]
  for b in [2,3,4]:
   for sub in it.combinations(range(n),b):
    s=p[:,sub];t=p[:,[j for j in range(n) if j not in sub]]
    pos=xyz[s].sum(1)
    en=9*(pos*pos).sum(1)
    vals=q[s]
    coef=vals.sum(1)/vals.prod(1)
    if b==2:
     Cs.append(canon(t))
     W.append(-.5*coef)
    def put(cond,x,v):
     if not cond.any():return
     I.append(block[cond].astype(np.int32))
     V.append(v[cond])
     J.append(mapped(x).astype(np.int32))
    if b in (2,3):
     ok=en<=81
     j=(pos[ok]+3)@np.array([49,7,1])
     add=np.flatnonzero((np.indices((7,7,7))-3).__pow__(2).sum(0).ravel()<=9)
     l=np.searchsorted(add,j)
     val=.04*((9*(xyz[s]*pos[:,None,:]).sum(2))/vals).sum(1) if b==2 else -coef
     put(ok,np.column_stack((t[ok],l)),val)
    if b in (3,4):
     ok=en==0
     val=.02*(((rad[s].sum(1,keepdims=True)-2*rad[s])*vals).sum(1)/vals.prod(1)) if b==3 else -coef
     put(ok,t[ok],val)
  for j in range(n):
   ok=p[:,j]==zero
   if ok.any():
    I.append(block[ok].astype(np.int32));J.append(mapped(np.delete(p[ok],j,axis=1)).astype(np.int32));V.append(np.full(ok.sum(),.02*drive))
 # subsets ordered by block, subset, row
 vals=np.concatenate(V)
 R=sparse.csr_matrix((vals,(np.concatenate(I),np.concatenate(J))),shape=(len(u),len(idx)))
 del I,J,V
 rows=np.concatenate([np.tile(b,math.comb(n,2)) for b in np.array_split(np.arange(len(u)),64)])
 c,k=np.unique(np.concatenate(Cs),return_inverse=True)
 rest=c[:,None]//(128**np.arange(n-2))%128
 fn=lambda pts:np.concatenate([checked(a) for a in np.array_split(pts,128)])
 a=fn(u);b=fn(rest)
 D=sparse.csr_matrix((np.concatenate(W),(rows,k)),shape=(len(u),len(c)))
 E=sparse.csr_matrix((2*b[k]/a[rows],(k,rows)),shape=D.shape[::-1])
 return R,D,E
if __name__=='__main__':
 idx,A,B=load(4)
 ids=[i for p,i in idx.items() if len(p)==4]
 u=np.array([p for p in idx if len(p)==4])
 R,D,E=factors(idx,u)
 L=(A+.02*B)[ids]+sparse.csr_matrix((q[u].sum(1),(np.arange(len(u)),ids)),shape=R.shape)
 print(abs(L[:,ids]-D@E).max(),abs(L[:,np.setdiff1d(np.arange(len(idx)),ids)]-R[:,np.setdiff1d(np.arange(len(idx)),ids)]).max())
