"""Reduce the static residual before pricing, split the cost by zero-mode count."""
from pathlib import Path
import sys,tempfile
here8=Path(__file__).resolve().parent
root=here8.parent
sys.path.insert(0,str(root/'goal03r3/projected'))
from precondition import load,group,canon,edge,forces,np,xyz,H,keys,act,q,zero
from edge import add,decode
def channels(direction=None):
 a=np.load(root/'goal03r7/triad.npz')
 z=a['z'] if direction is None else np.load(here8/'visible.npz')['Z']@direction
 ix=load(5)[0]
 x=edge(ix)[0]
 f=forces()
 for n in (5,6):
  if n==5:
   p=np.array([u for u in ix if len(u)==5])
   Z=z[[v for u,v in ix.items() if len(u)==5]]
  else:p=decode(x);Z=z[len(ix):]
  ids=[]
  for j in range(n):
   ids.append(np.concatenate([canon(v) for v in np.array_split(np.delete(p,j,1),1+len(p)//4096)]))
  u,m,c=group(ids,[Z[:,None]]*n,n-1)
  k=np.array([H[tuple(-r)] for r in xyz[u].sum(1)])
  for l in ([3] if n==5 else [2,3]):
   r={(5,3):35,(6,2):21,(6,3):56}[n,l]*m*f[l-2,k]*c[:,0]**2
   order=np.argsort(-r)
   print('channel',n,l,len(u),'total',np.sqrt(r.sum()),'tail',[(n0,np.sqrt(r[order[n0:]].sum())) for n0 in (100,500,2000,5000,15000,40000)],flush=True)
   yield n,l,u[order],k[order],c[order,0],r[order]
def reduce(deg,groups):
 total=np.zeros((deg+1,3));count=0
 with tempfile.TemporaryDirectory() as tmp:
  files=[open(Path(tmp)/str(i),'wb+') for i in range(32)]
  cache=[]
  def flush():
   A=np.concatenate(cache)
   j=A[:,0]%len(files)
   cut=np.bincount(j,minlength=len(files)).cumsum()
   for f,data in zip(files,np.split(A[j.argsort()],cut[:-1])):data.tofile(f)
   cache.clear()
  for l,u,k,c in groups:
   for v,i,b in zip(u,k,c):
    p,w,s=add(i,l)
    h=(s+keys[v].sum(0)).argmin(1)
    z=np.sort(np.column_stack((act[h[:,None],v],act[h[:,None],p])),axis=1)@(128**np.arange(deg))
    cache.append(np.column_stack((z,(b*w).view(np.int64))))
    if len(cache)>=256:flush()
  if cache:flush()
  for f in files:
   f.seek(0)
   a=np.fromfile(f,np.int64).reshape(-1,2)
   f.close()
   x,j=np.unique(a[:,0],return_inverse=True)
   count+=len(x)
   w=np.bincount(j,weights=a[:,1].copy().view(np.float64))
   for ids in np.array_split(np.arange(len(x)),1+len(x)//7000):
    p=x[ids,None]//(128**np.arange(deg))%128
    h=keys[p].sum(1);b=h==h.min(1,keepdims=True)
    ii,jj=np.where(b)
    assert np.array_equal(np.sort(act[jj[:,None],p[ii]],axis=1),p[ii])
    fac=np.ones(len(ids))
    for n in range(1,deg):fac*=1+(p[:,:n]==p[:,n,None]).sum(1)
    r=fac*b.sum(1)/(48*q[p].prod(1))*w[ids]**2
    rate=q[p].sum(1)
    for k in range(3):
     total[:,k]+=np.bincount((p==zero).sum(1),weights=r/rate**k,minlength=deg+1)
 print('degree',deg,'orbits',count,'norm by zero count',np.sqrt(total[:,0]),'total weighted',np.sqrt(total.sum(0)),flush=True)
 return total
def run(direction=None):
 groups={7:[],8:[]};tail={7:0.,8:0.}
 for n,l,u,k,c,r in channels(direction):
  cut={(5,3):15000,(6,2):40000,(6,3):5000}[n,l]
  deg=n+l-1
  groups[deg].append((l,u[:cut],k[:cut],c[:cut]))
  tail[deg]+=np.sqrt(r[cut:].sum())
 print('tails',tail,flush=True)
 out={str(i):reduce(i,v) for i,v in groups.items()}
 bound=np.linalg.norm([np.sqrt(x[:,0].sum())+tail[int(i)] for i,x in out.items()])
 if direction is None:
  name='cost.npz';signal=np.load(root/'goal03r7/triad.npz')['y']
 else:
  name='joint.npz';signal=direction@np.load(here8/'visible.npz')['y']
  out['direction']=direction
 print('signal',signal,'price',bound,'break even',abs(signal)/bound,flush=True)
 np.savez(here8/name,tail=list(tail.values()),**out)
if __name__=='__main__':
 if '--joint' in sys.argv:run(np.array([1.,.263,.268,.274,.017]))
 else:run()
