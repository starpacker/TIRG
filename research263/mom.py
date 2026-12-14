from pathlib import Path
import sys,itertools as it,math,functools
from collections import defaultdict
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply,gmres
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research259'))
from lead import K,w,m
P=list(K);H={k:i for i,k in enumerate(P)}
zero=H[0,0,0]
q=np.array([1+m+t for t in K.values()])
act=np.array([[H[tuple(i*x[j] for i,j in zip(s,r))] for x in P] for r in it.permutations(range(3)) for s in it.product([-1,1],repeat=3)])
cache={}
def orb(p):
 a=tuple(sorted(p))
 if a in cache:return cache[a]
 orbit=[tuple(z) for z in np.sort(act[:,a],axis=1).tolist()]
 t=min(orbit)
 cache.update(dict.fromkeys(orbit,t))
 return t
@functools.lru_cache(None)
def tuples(n,u):
 if n==0:return [((),1)] if u==(0,0,0) else []
 if n==1:return [((H[u],),1)] if u in H else []
 out=[]
 for i,x in enumerate(P):
  for p,a in tuples(n-1,tuple(z-t for z,t in zip(u,x))):
   if p[0]>=i:out.append(((i,)+p,a*n//(1+p.count(i))))
 return out
def row(p,N):
 d=defaultdict(lambda:[0.,0.])
 d[p][0]=-sum(q[i] for i in p)
 for a,i in enumerate(p):
  rem=p[:a]+p[a+1:]
  if i==zero:d[orb(rem)][1]+=sum(v/h for v,h in zip(K.values(),q))
  for j,n in enumerate([3,2]):
   for l in range(min(len(rem),n)+1):
    if len(rem)+n-2*l>N:continue
    for sub in it.combinations(range(len(rem)),l):
     fixed=tuple(122-rem[b] for b in sub)
     rest=tuple(x for b,x in enumerate(rem) if b not in sub)
     f=math.perm(n,l)/math.prod(q[x] for x in fixed)
     u=tuple(P[i][k]-sum(P[b][k] for b in fixed) for k in range(3))
     for z,mul in tuples(n-l,u):
      t=f*mul
      if j:
       r,s=fixed+z
       t*=w(P[r],P[s])
      else:t*=-1/6
      if t:d[orb(rest+z)][j]+=t
 return d
def matrix(N):
 pts=[(),(zero,)]+sorted(set(orb((i,122-i)) for i in range(123)))
 idx={p:i for i,p in enumerate(pts)}
 I=[];J=[];A=[];B=[]
 for i,p in enumerate(pts):
  for z,(a,b) in row(p,N).items():
   if z not in idx:idx[z]=len(pts);pts.append(z)
   I.append(i);J.append(idx[z]);A.append(a);B.append(b)
 n=len(pts)
 print('basis',N,n,len(I),flush=True)
 return idx,*[sparse.csr_matrix((v,(I,J)),shape=(n,n)) for v in (A,B)]
def run(N):
 idx,A,B=matrix(N)
 Q=A[1:,1:]
 x,info=gmres(sparse.diags(1/Q.diagonal())@Q,-A[1:,0].toarray().ravel()/Q.diagonal(),rtol=1e-12)
 assert not info
 x=np.r_[1.,x]
 obs=[idx[orb((i,122-i))] for i in [H[1,j,0] for j in range(3)]]
 print('passive',x[obs]+1/q[[H[1,j,0] for j in range(3)]],np.max(abs(A@x)))
 for g in [.01,.02,-.02]:
  G=A+g*B
  y=expm_multiply(G,g*(B@x),start=0,stop=.064,num=17)
  # integrate exactly via augmented constant
  T=sparse.bmat([[G,sparse.csr_matrix((g*(B@x))[:,None])],[None,sparse.csr_matrix((1,1))]],format='csr')
  v=expm_multiply(T,np.r_[x*0,1.],start=0,stop=.064,num=17)
  print('g',g,(v[16,obs]-v[12,obs]),'scaled',(v[16,obs]-v[12,obs])/g**2,'deriv',y[16,obs])
if __name__=='__main__':
 for a in sys.argv[1:]:run(int(a))
