"""Test projected coercivity and measure exactly what a full-space bound needs."""
from tower import *
from scipy.sparse.linalg import cg
def test(k,N):
 S,n,t,M,ps=form(k,N)
 print('trial',k,N,len(n),flush=True)
 low=np.flatnonzero(n<2)
 high=np.flatnonzero(n>=2)
 assert len(low)==2
 A=S[low][:,low].toarray()
 B=S[high][:,low].toarray()
 C=S[high][:,high]
 a=eigsh(C,k=1,which='LA',tol=1e-9,v0=np.cos(high),return_eigenvectors=False)[0]
 print('high edge',a,flush=True)
 for mode in ['all','only78']:
  pay=np.ones(len(high)) if mode=='all' else np.isin(n[high],[7,8]).astype(float)
  lo=0.;hi=16.
  for j in range(9):
   u=(hi+lo)/2
   x=-C-sparse.diags(u*pay)
   lam=eigsh(x,k=1,which='SA',tol=1e-6,v0=np.cos(high),return_eigenvectors=False)[0]
   if lam>0:lo=u
   else:hi=u
  print(mode,'projected loss of coercivity',lo,hi,flush=True)
  for c in [lo/3,lo*.65,lo*.9]:
   x=-C-sparse.diags(c*pay)
   W=[]
   for b in B.T:
    ans,info=cg(x,b,rtol=1e-10,maxiter=2500,M=sparse.diags(1/x.diagonal()))
    assert info==0
    W.append(ans)
   G=A+np.array(W)@B
   def value(m):
    h=np.array([1.,np.sqrt(q[zero])*m])
    return h@G@h
   ends=np.array([value(r) for r in [.45,1.2]])
   print(mode,'c',c,'Schur',G.ravel(),'projected RMS ceiling',np.sqrt(ends/c),flush=True)
if __name__=='__main__':
 for k,N in [(3,12),(4,16),(4,24)]:test(k,N)
