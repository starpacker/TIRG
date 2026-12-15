"""One stationary equation per selected orbit, used as a dual preconditioner.
No dynamic truncation added and no density reconstruction.
"""
from pathlib import Path
import sys
out=Path(__file__).resolve().parent
root=out.parents[1]
sys.path.insert(0,str(root/'research267'))
from factor import *
from dual import forces
def norm(a):
 return np.concatenate([checked(b)/q[b].prod(1) for b in np.array_split(a,1+len(a)//4096)])
def group(indices,coeffs,d):
 z,ix=np.unique(np.concatenate(indices),return_inverse=True)
 u=z[:,None]//(128**np.arange(d))%128
 m=norm(u)
 raw=np.concatenate(coeffs)
 return u,m,np.stack([np.bincount(ix,weights=t) for t in raw.T],axis=1)
def form(p,X,save=False):
 n=p.shape[1]
 m=norm(p)
 y=X/(q[p].sum(1)*np.sqrt(m))[:,None]
 def gram(a,b):return a.T@(b[:,None]*a)
 powers=forces()
 parts={}
 for k in (2,3):
  parts[n+k-1]=gram(y,m*math.comb(n+k-1,k)*(q[p]*powers[k-2,p]).sum(1))
 ids={j:[] for j in range(n-4,n+1)}
 vals={j:[] for j in ids}
 def store(d,rows,fac,select=slice(None)):
  if not len(rows):return
  ids[d].append(canon(rows))
  vals[d].append(y[select]*np.asarray(fac).reshape(-1,1))
 for j in range(n):
  ok=p[:,j]==zero
  store(n-1,np.delete(p[ok],j,axis=1),.02*drive,ok)
 lookup={tuple(r):i for i,r in enumerate(xyz)}
 for b in (2,3,4):
  for mask in it.combinations(range(n),b):
   s=p[:,mask];rest=p[:,[i for i in range(n) if i not in mask]]
   k=xyz[s].sum(1)
   K2=9*(k*k).sum(1)
   coef=q[s].sum(1)/q[s].prod(1)
   if b==2:store(n,rest,-.5*coef)
   if b<=3:
    ok=K2<=81
    i=np.array([lookup[tuple(r)] for r in k[ok]])
    a=.04*((9*(xyz[s[ok]]*k[ok,None,:]).sum(2))/q[s[ok]]).sum(1) if b==2 else -coef[ok]
    store(n-b+1,np.column_stack((rest[ok],i)),a,ok)
   if b>=3:
    ok=K2==0
    a=.02*((rad[s[ok]].sum(1,keepdims=True)-2*rad[s[ok]])*q[s[ok]]).sum(1)/q[s[ok]].prod(1) if b==3 else -coef[ok]
    store(n-b,rest[ok],a,ok)
 for d in ids:
  if not ids[d]:continue
  u,m2,v=group(ids[d],vals[d],d if d<n else n-2)
  if d==n:
   if save:np.savez(out/'cachepair.npz',u=u,v=v)
   charges=xyz[u].sum(1)
   c=np.array([2*sum(mult/q[i]/q[j] for (i,j),mult in tuples(2,tuple(-r))) for r in charges])
   m2=m2*c*math.comb(n,2)
  parts[d]=gram(v,m2)
  print('degree, grouped count',d,len(u),flush=True)
 return parts
if __name__=='__main__':
 b=np.load(root/'goal03r2/cacheextended.npz')
 p=b['tags'];D=b['residual']
 # active and active-passive difference; operator here is always active.
 X=np.column_stack((D[:,:2].reshape(-1,4),(D[:,:2]-D[:,2:]).reshape(-1,4)))
 y=(b['lam'][:2]-b['lam'][2:]).ravel()
 g=form(p,X,True)
 for k in sorted(g):print(k,np.sqrt(np.diag(g[k]))[:4]/abs(y))
 V=sum(g.values())
 print('unit before',np.sqrt(np.diag(X.T@X))[:4]/abs(y))
 print('unit after',np.sqrt(np.diag(V))[:4]/abs(y))
 print('joint unit',1/np.sqrt(y@np.linalg.solve(V[:4,:4],y)))
 for j in (0,2):
  for a in (0,.4,1):
   v=np.eye(8)[j]+a*np.eye(8)[j+1]
   print(j,a,'before/after',np.linalg.norm(X@v)/abs(y@v[:4]),np.sqrt(v@V@v)/abs(y@v[:4]))
 np.savez(out/'gram.npz',p=p,X=X,y=y,**{str(k):v for k,v in g.items()})
