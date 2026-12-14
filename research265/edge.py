from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research264'))
from dual import *
here=Path(__file__).parent
salt=np.random.default_rng(265).integers(2**64,size=123,dtype=np.uint64)
keys=salt[act.T]
@functools.lru_cache(None)
def add(i,n):
 t=tuples(n,P[i])
 p=np.array([z for z,r in t])
 wts=np.array([r*(-1/6 if n==3 else .02*w(P[z[0]],P[z[1]])) for z,r in t])
 return p,wts,keys[p].sum(1)
def upper(idx,n):
 N=6-n+1
 xs=[];vals=[];js=[]
 for p,j in idx.items():
  if len(p)!=N:continue
  for a,i in enumerate(p):
   pr=p[:a]+p[a+1:]
   z,wts,s=add(i,n)
   k=(s+keys[list(pr)].sum(0)).argmin(1)
   u=np.column_stack((np.broadcast_to(pr,(len(k),len(pr))),z))
   code=(np.sort(act[k[:,None],u],axis=1)@(128**np.arange(6)))
   xs.append(code);vals.append(wts);js.append(np.full(len(code),j,np.int32))
 return np.concatenate(xs),np.concatenate(vals),np.concatenate(js)
def decode(x):return x[:,None]//(128**np.arange(6))%128
def canonical(x):
 u=decode(x)
 y=np.sort(act[:,u],axis=2)
 code=y@(128**np.arange(6))
 # hash minima are unique up to the stabilizer; verify explicitly
 score=keys[u].sum(1)
 assert np.all((score!=score.min(1,keepdims=True))|(code.T==x[:,None]))
 size=48/(code==x).sum(0)
 fac=np.ones(len(u))
 for j in range(1,6):fac*=1+(u[:,:j]==u[:,j,None]).sum(1)
 return fac/q[u].prod(1)/size,q[u].sum(1)
def edge(idx):
 file=here/'tmp6.npz'
 if file.exists():
  f=np.load(file)
  return f['x'],f['n'],f['rate'],sparse.csr_matrix((f['v'],f['j'],f['p']),shape=(len(f['x']),len(idx)))
 a,b,c=[np.concatenate(y) for y in zip(upper(idx,2),upper(idx,3))]
 x,i=np.unique(a,return_inverse=True)
 T=sparse.csr_matrix((b,(i,c)),shape=(len(x),len(idx)))
 T.eliminate_zeros()
 print('edges',len(a),T.nnz,len(x),flush=True)
 norm,rate=np.vstack([np.column_stack(canonical(z)) for z in np.array_split(x,64)]).T
 np.savez(file,x=x,n=norm,rate=rate,v=T.data,j=T.indices,p=T.indptr)
 return x,norm,rate,T
if __name__=='__main__':
 idx,Y,h,z=dual(5)
 x,norm,rate,T=edge(idx)
 C=np.exp(m*m)
 d=np.array(list(map(len,idx)))
 U=T@(z*(d==4)+(h@Y)*(d==5))
 print('static',np.sqrt((C-1)*(norm@(U*U))))
 for sel in [d==4,d==5,d>=4]:
  R=T@(Y*sel).T
  print('dynamic',.471*np.sqrt(C)*(h@np.sqrt(norm@(R*R))))
