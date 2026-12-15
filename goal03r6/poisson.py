"""Pay the lower stationary equations, then bound the remaining upper block."""
from lift import *
from edge import decode
from dual import forces
def solve():
 d=np.load(here6/'pair.npz')
 t=np.load(here6/'tail.npz')
 y=t['center']
 ix,_,_=load(5)
 _,adj,_,_,r=model()
 op=LinearOperator((len(r)-1,)*2,lambda z:-adj(np.r_[0.,z/r[1:]])[1:])
 sol=[]
 for j in range(2):
  rhs=d['source'][:,1,j]
  z,info=gmres(op,rhs[1:],rtol=2e-13,restart=60,maxiter=5)
  assert not info
  z=np.r_[0.,z/r[1:]]
  defect=rhs+adj(z)
  print('center and in-band maximum defect',defect[0],abs(defect[1:]).max(),flush=True)
  assert abs(defect[0]-d['center'][2,j])<1e-14
  sol.append(z)
 Z=np.array(sol).T
 ids=[i for p,i in ix.items() if len(p)==5]
 p=np.array([p for p in ix if len(p)==5])
 from factor import checked
 m=np.concatenate([checked(z) for z in np.array_split(p,8)])/q[p].prod(1)
 x,n,_,_=edge(ix)
 a=decode(x)
 f=forces()
 blocks={}
 for name,deg,l,pts,wt,b in [('53',5,3,p,m,Z[ids]),('62',6,2,a,n,Z[len(ix):]),('63',6,3,a,n,Z[len(ix):])]:
  w=wt*math.comb(deg+l-1,l)*(q[pts]*f[l-2,pts]).sum(1)
  blocks[name]=b.T@(b*w[:,None])
 G=t['7']+t['8']
 for label,A in [('direct',G),*blocks.items()]:
  c=np.linalg.solve(A,y)
  print(label,'single lag prices',np.sqrt(np.diag(A))/abs(y),'joint min',1/np.sqrt(y@c),c/c[0])
 from scipy.optimize import minimize_scalar
 def price(u,detail=False):
  c=np.array([u,(1-u*y[0])/y[1]])
  v=[np.sqrt(c@M@c) for M in (t['7'],blocks['53'],blocks['62'],t['8'],blocks['63'])]
  ans=np.hypot(sum(v[:3]),sum(v[3:]))
  if detail:print('combined triangle',ans,c/c[0],v)
  return ans
 best=minimize_scalar(lambda z:price(z/y[0]))
 price(best.x/y[0],True)
 np.savez_compressed(here6/'static.npz',**blocks,y=y,z=Z)
if __name__=='__main__':solve()
