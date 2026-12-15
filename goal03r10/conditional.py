from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
here10=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'goal03r9'))
from fifth import blocks, q, zero, sparse, np, eigsh
from scipy.sparse.linalg import cg
r=q[zero]
def form(k):
 (A,B,C,R,T),t,d=blocks(k)
 assert abs(R-R.T).max()<1e-10 and abs(T-T.T).max()<1e-10
 I=sparse.eye(len(t))
 raw=[A-C/r-(T+r*I)/2-I/(4*r),B+r*R/2,C+r*(T+r*I)/2+I/2,-r*I/12]
 return [((z+z.T)*.5).tocsr() for z in raw],t,d
def at(G,x):return G[0]+x*G[1]+x*x*G[2]+x**4*G[3]
def solve(H,t,target=0):
 v=H[0,1:].toarray().ravel()
 M=-H[1:,1:]-target*sparse.eye(len(v))
 scale=1/np.sqrt(t[1:])
 P=sparse.diags(scale)
 J=P@M@P
 m=eigsh(J,k=1,which='SA',v0=np.cos(np.arange(len(v))),return_eigenvectors=False,tol=1e-6)[0]
 if m<=0:return m,float('inf')
 x,info=cg(J,v*scale,rtol=1e-10)
 assert not info
 return m,H[0,0]+x@(v*scale)
if __name__=='__main__':
 for k in (3,4,5):
  G,t,d=form(k)
  print('cap',k,'diagonal vacuum',[z[0,0] for z in G],flush=True)
  for x in [-6,-4,-3,-2,-1,-.5,0,.5,1,1.5,2,2.5,3,3.5,4,5,6]:
   M=at(G,x)
   m,U=solve(M,t,1.)
   print('x, gap, vacuum, Schur',x,m,M[0,0],U,flush=True)
