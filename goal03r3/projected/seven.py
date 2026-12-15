from precondition import *
from edge import add
import tempfile
f=np.load(out/'cache5.npz')
u,C,k,wt,y=[f[n] for n in ('u','C','k','wt','y')]
cf=forces()
wt*=21/56*cf[0,k]/cf[1,k]
N=40000
T=C[N:].T@(wt[N:,None]*C[N:])
ix,_,_=load(5)
a5=np.array([p for p in ix if len(p)==5])
idx=[j for p,j in ix.items() if len(p)==5]
Z=np.stack([np.load(root/f'goal03r2/cacheact{i}.npz')['z'][:,idx] for i in (1,2)]).reshape(4,-1)
pts=np.array([p for p,_ in tuples(3,(2,2,0))])
n0=sum(len(tuples(j,(2,2,0))) for j in [1,2])
W=np.array([np.load(root/f'goal03r2/cacheact{i}.npz')['t'][n0:n0+len(pts)] for i in (1,2)])
U=(H[1,0,0],H[1,2,0]);V=(H[1,1,0],)*2
ids=[];vals=[]
for j in range(5):
 ids.append(canon(np.delete(a5,j,1)));vals.append(Z.T)
for j in range(3):
 for l,pair in enumerate((V,U)):
  z=np.column_stack((np.delete(pts,j,1),np.broadcast_to(122-np.array(pair),(len(pts),2))))
  ids.append(canon(z))
  a=np.zeros((len(z),4));a[:,1::2]=(1-2*l)*W[:,:,l].T
  vals.append(a)
b,t,D=group(ids,vals,4)
k4=np.array([H[tuple(-a)] for a in xyz[b].sum(1)])
print('parents',N,len(b),flush=True)
G=np.zeros((4,4));count=0
C=np.vstack((C[:N],D))
with tempfile.TemporaryDirectory() as tmp:
 files=[open(Path(tmp)/str(i),'wb+') for i in range(64)]
 for i in range(len(C)):
  if i<N:a,h,s=add(k[i],2);r=u[i]
  else:a,h,s=add(k4[i-N],3);r=b[i-N]
  j=(s+keys[r].sum(0)).argmin(1)
  z=np.sort(np.column_stack((act[j[:,None],r],act[j[:,None],a])),axis=1)@(128**np.arange(7))
  if i%256==0:buf=[]
  buf.append(np.column_stack((z,np.full_like(z,i),np.rint(300*h).astype(np.int64))))
  assert abs(h-np.rint(300*h)/300).max()<1e-12
  if (i+1)%256==0 or i+1==len(C):
   a1=np.concatenate(buf);part=a1[:,0]%64
   perm=part.argsort();cut=np.bincount(part,minlength=64).cumsum()
   for g,h1 in zip(files,np.split(a1[perm],cut[:-1])):h1.tofile(g)
 for j,g in enumerate(files):
  g.seek(0);data=np.fromfile(g,dtype=np.int64).reshape(-1,3);g.close()
  if not len(data):continue
  z,inv=np.unique(data[:,0],return_inverse=True);count+=len(z)
  V=np.stack([np.bincount(inv,weights=v[data[:,1]]*data[:,2]/300) for v in C.T],axis=1)
  for block in np.array_split(np.arange(len(z)),1+len(z)//6000):
   p=z[block,None]//(128**np.arange(7))%128
   V[block]*=np.sqrt(norm(p))[:,None]
  G+=V.T@V
  if j%10==0:print('reduce',j,count,flush=True)
print('seven',count,np.sqrt(G.diagonal())/abs(y),np.sqrt(T.diagonal())/abs(y))
np.savez(out/'seven.npz',G=G,T=T,y=y)
