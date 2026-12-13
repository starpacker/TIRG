from psd import *
from scipy.special import logsumexp,softmax
from scipy.optimize import minimize
orb=sorted(orbits)
ids={d:j for j,d in enumerate(orb)}
def index(v):return ids[tuple(sorted(map(abs,v)))]
data=[]
for j,z in enumerate(orb):
 X=np.array([x for x in K if sub(z,x) in K])
 Y=z-X
 v=(X*Y).sum(1)
 W=np.sqrt((1+(X*X).sum(1))*(1+(Y*Y).sum(1)))
 D=np.outer(v/W,v/W)
 R=(X@Y.T)*(Y@X.T)/np.outer(W,W)
 idx=np.array([[index(x-y) for y in Y] for x in X])
 data.append((j,D,R,idx))
def calc(b):
 ls=[];gs=[]
 for j,D,R,idx in data:
  A=(1-b[j])*D+b[idx]*R
  w,V=np.linalg.eigh(A)
  v=V[:,-1]
  g=np.bincount(idx.ravel(),(np.outer(v,v)*R).ravel(),minlength=len(b))
  g[j]-=v@D@v
  ls.append(w[-1]);gs.append(g)
 return logsumexp(np.array(ls)*s)/s,softmax(np.array(ls)*s)@np.array(gs)
b=np.zeros(len(orb))
for s in [.5,2,10,60]:
 q=minimize(calc,b,method='L-BFGS-B',jac=True,options={'maxiter':80})
 b=q.x; print(s,q.fun,flush=True)
 np.savetxt('grad.txt',np.rint(b*100000).astype(int),fmt='%d')
