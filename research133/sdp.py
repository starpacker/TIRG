from pilot import *
from functools import lru_cache
@lru_cache(None)
def layout():
 ds=sorted(orbits)
 pts=[[x for x in K if sub(d,x) in K] for d in ds]
 offs=np.cumsum([0]+[len(p)**2 for p in pts])
 idx={d:{x:offs[i]+j for j,x in enumerate(p)} for i,(d,p) in enumerate(zip(ds,pts))}
 jump=[]
 for i,(d,p) in enumerate(zip(ds,pts)):
  for x in p:
   for u in p:
    h=sub(x,sub(d,u))
    order=sorted(range(3),key=lambda k:abs(h[k]))
    def norm(z):return tuple(z[k] if h[k]>=0 else -z[k] for k in order)
    m=norm(h)
    jump.append((idx[m][norm(x)]-idx[m][next(iter(idx[m]))])*len(idx[m])+idx[m][norm(u)])
 return np.array(jump),offs
def solve(beta,mix,s,c,n):
 jump,offs=layout()
 data,var=build(beta,mix)
 def join(arr):return np.concatenate([A.ravel() for A in arr])
 den=join([np.sqrt(np.outer((2*s*(a+1)-s*s)*b,(2*s*(a+1)-s*s)*b)) for M,R,a,b in data])
 assert np.allclose(den,den[jump])
 U=join([M for M,R,a,b in data])/den
 V=join([R for M,R,a,b in data])/den
 assert np.allclose(U[jump],V)
 X=1.1*V-.1*U
 for j in range(n):
  # project symmetric blocks below c
  best=-1;Y=X.copy()
  for k,(a,b) in enumerate(zip(offs,offs[1:])):
   m=len(P[k][0]);B=Y[a:b].reshape(m,m)
   w,H=np.linalg.eigh(B)
   best=max(best,w[-1])
   J=H[:,w>c]
   if J.size:B-= (J*(w[w>c]-c))@J.T
  if j%20==0:print(j,best,flush=True)
  if best<c+.0001:break
  X=Y+.85*(Y-X)-.5*((Y-U)+(Y-U)[jump])-.85*.5*((Y-X)+(Y-X)[jump])
 return X,var
if __name__=='__main__':solve(0,1,15,.35,121)
