"""Exactly antisymmetric cut functional, at equal total degree through four."""
from lift import *
from scipy.linalg import expm
from functools import lru_cache
def model_current(table,Y):
 lookup={}
 for k,d in table.items():
  t=np.array(list(d));s=t.argsort()
  lookup[k]=t[s],np.array(list(d.values()))[s]
 @lru_cache(None)
 def j(p):
  if len(p)<2:return np.zeros(3)
  i=H[tuple(-np.sum([P[l] for l in p],axis=0))]
  v=-q[i]*Y[:,table[len(p)+1][canon(np.array([p+(i,)]))[0]]]
  if i==zero:
   v[1:]+=.02*drive*Y[1:,table[len(p)][canon(np.array([p]))[0]]]
  for l in (2,3):
   z,weight,_=add(i,l)
   a=weight@contract(z,p,Y,lookup)
   if l==2:a[0]=0.
   v+=a
  return v
 def flow(p):
  return j(orb(tuple(p)))
 def J(a,b):
  if len(a)==1:return -2*flow(b)
  if len(b)==1:return 2*flow(a)
  assert len(a)==len(b)==2
  return sum((flow(a+(l,))-flow(b+(k,)) for k,l in zip(a,b)),np.zeros(3))
 return J,flow
def compute():
 table,Y=static()
 J,flow=model_current(table,Y)
 def modes(labels):return tuple(sorted(x for x in labels))
 groups=sorted({modes(s) for k in (1,2,3) for s in it.combinations(legs,k)})
 rem={}
 blocks={}
 for a in groups:
  rest=list(legs)
  for k in a:rest.remove(k)
  rem[a]=modes(rest)
  pts,idx,A,B=block(len(a),tuple(np.sum([P[l] for l in a],axis=0)))
  blocks[a]=(pts,idx,A,B)
 flux={}
 for a in groups:
  b=rem[a]
  if b in flux:flux[a]=-flux[b].transpose((1,0,2));continue
  flux[a]=np.array([[J(p,r) for r in blocks[b][0]] for p in blocks[a][0]])
  print('pair',a,b,'shape',flux[a].shape,'max current',np.max(abs(flux[a]),axis=(0,1)),flush=True)
 print('distinct single-derivative moments',flush=True)
 # exact equality of the single-leg derivatives and the current in the frozen stationary truncations
 for i in set(legs):
  a=rem[(i,)]
  print('slope',i,flow(a),flush=True)
 @lru_cache(None)
 def step(a,gap,col):
  _,_,A,B=blocks[a]
  return expm(.004*gap*(A+(.02 if col else 0)*B).toarray().T)
 @lru_cache(None)
 def history(row,col):
  # row is legs in order from cut towards outermost times, distances from cut
  start=tuple(k for t,k in row if not t)
  tail=tuple((t,k) for t,k in row if t)
  a=modes(k for t,k in row)
  idx=blocks[a][1]
  if not tail:
   x=np.zeros(len(idx));x[idx[modes(start)]]=1
   return x
  dt=tail[0][0]
  b=modes(k for t,k in tail)
  old=blocks[b][0]
  return insertion(old,start,idx,table).T@(step(b,dt,col)@history(tuple((t-dt,k) for t,k in tail),col))
 @lru_cache(None)
 def kernel(a,gap,col):
  b=rem[a]
  if len(a)>len(b):return -kernel(b,gap,col).T
  left=blocks[a];right=blocks[b]
  g=.02 if col else 0
  M=left[2]+g*left[3];N=(right[2]+g*right[3]).T
  G=sparse.bmat([[M,sparse.csr_matrix(flux[a][:,:,col])],[None,N]],format='csr')
  eye=np.eye(G.shape[0],M.shape[0])
  return expm_multiply(G.T*(gap*.004),eye)[M.shape[0]:].T
 # shape / orientation checks
 data=np.zeros((625,3,3))
 for i,t in enumerate(time.T):
  levels=sorted(set(t))
  for u,v in zip(levels,levels[1:]):
   front=tuple(sorted((u-x,l) for x,l in zip(t,legs) if x<=u))
   back=tuple(sorted((x-v,l) for x,l in zip(t,legs) if x>=v))
   a=modes(k for d,k in front)
   for col in range(3):
    data[i,len(a)-1,col]+=history(front,col)@kernel(a,v-u,col)@history(back,col)
 assert abs(data+data[::-1,::-1]).max()<1e-15
 np.save(here6/'flux.npy',data)
if __name__=='__main__':compute()
