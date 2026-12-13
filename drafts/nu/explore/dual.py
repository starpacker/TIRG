from trial import K,d,conv,a,np
ix=lambda v:np.sum((v+6)*[1,13,169],axis=-1)
orbits,idx=np.unique(np.sort(abs(np.indices((13,)*3).reshape(3,-1).T-6)),axis=0,return_inverse=True)
idx=idx.ravel()
bs=[]
for j,x in enumerate(orbits):
 ii=np.where((np.square(x-K)).sum(1)<=9)[0]
 if len(ii):bs.append((j,idx[ix(K[ii,None]-K[ii])]))
from scipy.optimize import minimize
from scipy.special import logsumexp,softmax
def loss(b):
 ls=[];gs=[]
 for j,r in bs:
  A=1-b[j]+b[r]
  w,V=np.linalg.eigh(A)
  v=V[:,-1]
  g=np.bincount(r.ravel(),np.outer(v,v).ravel(),minlength=len(b))
  g[j]-=v.sum()**2
  ls.append(w[-1]);gs.append(g)
 return logsumexp(np.array(ls)*s)/s,softmax(np.array(ls)*s)@np.array(gs)
b=np.zeros(len(orbits))
for s in (.3,1,10,100):
 q=minimize(loss,b,method='L-BFGS-B',jac=True,options={'maxiter':130})
 print(s,q.fun,q.nit,flush=True); b=q.x;np.save('b',b)
