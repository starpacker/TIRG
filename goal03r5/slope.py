"""Small-gap coefficient at fixed readout weights; single application of the generator."""
from interacting import *
from filtering import basis,kron
import mom
table,Y=static()
legs=tuple(H[tuple(a)] for a in camera)
mom.orb=lambda p:tuple(sorted(p))
@functools.lru_cache(None)
def slope(p,groups,N):
 # The derivative occurs while p is being propagated. Earlier times then have zero gaps.
 if N==5:groups=(tuple(sorted(it.chain.from_iterable(groups))),)
 raw=mom.row(p,N)
 pt=list(raw)
 W=np.array([[a,a+.02*b,a+.02*b] for a,b in raw.values()])
 for i,other in enumerate(groups):
  if i==len(groups)-1:
   return (W*(insertion(pt,other,None,table)@Y.T)).sum(0)
  z=tuple(sorted(p+tuple(it.chain.from_iterable(groups[:i+1]))))
  tar=tuple(map(int,np.sum([P[l] for l in z],axis=0)))
  idx={u:j for j,u in enumerate([a for k in range(1,min(len(z)+2,N)+1) for a,_ in tuples(k,tar)])}
  W=insertion(pt,other,idx,table).T@W
  ii=np.flatnonzero(abs(W).sum(1)>0)
  a=list(idx);pt=[a[j] for j in ii];W=W[ii]
def get(t,N):
 levels=sorted(set(t))
 rows=tuple(tuple(sorted(legs[i] for i,v in enumerate(t) if v==k)) for k in levels)
 val=np.zeros(3)
 for i in range(1,len(rows)):
  p=tuple(sorted(it.chain.from_iterable(rows[i:])))
  val+=(levels[i]-levels[i-1])*slope(p,rows[:i][::-1],N)
 return val
F=kron([basis(x) for x in 2.670105867352688+np.array([9,45,18,18])])
for n in (3,4,5):
 # n=5 suffices after a single generator, all nonterminal products have <=5 legs
 D=np.array([get(t,n) for t in time.T])
 if n==5:
  ref=np.array([get(np.eye(4,dtype=int)[i],n) for i in range(4)])
  print('full slopes per leg',ref,flush=True)
  print('additivity',abs(D-time.T@ref).max(),flush=True)
  assert abs(D-time.T@ref).max()<1e-12
 print('cap',n,flush=True)
 for row in [(0,2,1,1),(1,0,1,1)]:
  i=np.ravel_multi_index(row,(5,)*4)
  w=(F[i]-F[624-i])/2
  print('linear extrapolation at .004',row,.004*w@D,flush=True)
 np.save(folder/f'slope{n}.npy',D)
