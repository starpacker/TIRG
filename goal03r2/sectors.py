"""Independently contract selected eighth Wick orbits in four separate forward/adjoint solves."""
from joint import *
folder=Path(__file__).resolve().parent
dd=[np.load(folder/f'cache{mode}{l}.npz') for mode in ('act','eq') for l in [1,2]]
Z=np.array([u['z'] for u in dd])
W=np.array([u['t'] for u in dd])
lam=np.array([u['Y'] for u in dd])
ix,_,_=load(5)
x,n,_,_=edge(ix);deg=decode(x)
ids=dict(zip(x,range(len(ix),len(ix)+len(x))))
dy={p:j for j,p in enumerate([p for k in range(1,5) for p,_ in tuples(k,(2,2,0))])}
pay=n*(q[deg]*forces()[1][deg]).sum(1)
peaks=np.argsort(-pay*Z[0,0,len(ix):]**2)[:25]
def calc(p):
 # inverse lift via labelled subsets, independent of joint.py's regrouping
 orbit=set(map(tuple,np.sort(act[:,p],axis=1).tolist()))
 cost=math.sqrt(fact(p)*len(orbit)/math.prod(q[k] for k in p))
 a=np.zeros((4,2));parents=[]
 for sel in it.combinations(range(8),3):
  k=H.get(total(tuple(p[j] for j in sel)))
  if k is not None:parents.append(tuple(p[j] for j in range(8) if j not in sel)+(k,))
 if parents:
  codes,ct=np.unique(canon(np.array(parents)),return_counts=True)
  for code,t in zip(codes,ct):
   j=ids[code]
   u=deg[j-len(ix)]
   a-=t*Z[:,:,j]*(fact(tuple(u))/fold(u))/fact(p)
 for j,pair in enumerate((V,U)):
  for u in orbit:
   z=list(u)
   for k in opp(pair):
    if k not in z:break
    z.remove(k)
   else:
    for sel in it.combinations(range(6),3):
     i=H.get(total(tuple(z[k] for k in sel)))
     if i is None:continue
     v=key(tuple(z[k] for k in range(6) if k not in sel)+(i,))
     a[:,1]-=(1-2*j)*W[:,dy[v],j]*fact(v)/(len(orbit)*fact(z))
 return a*cost
def opt(A,y):
 # min ||A(1,t)|| / |y.(1,t)| via projective Rayleigh problem
 u=np.linalg.solve(A.T@A,y)
 return u[1]/u[0],1/math.sqrt(y@u)
def report():
 D=np.array(arr)
 print('orbits',len(arr))
 for j in (0,1):
  S=D[:,j];E=D[:,j+2];v=lam[j];w=lam[j+2]
  if len(arr)<=25 and j==0:
   assert abs(np.linalg.norm(S[:,0])/[6.592727799e-9,1.5743140015e-8][j]-1)<1e-8
  d=S-E
  print('lag',j+1,'central diff',v-w,'active norms',np.linalg.norm(S,axis=0),'subtracted norms',np.linalg.norm(d,axis=0))
  print('alpha=1 diff',np.linalg.norm(d.sum(1)),'unchanged x density shift',np.linalg.norm(S.sum(1)))
  print('opt alpha & ratio: raw, centered shift, diff',opt(S,v),opt(S,v-w),opt(d,v-w))
 print('r8 best over both lags, raw',1/math.sqrt(lam[:2].ravel()@np.linalg.solve(D[:,:2].reshape(len(arr),4).T@D[:,:2].reshape(len(arr),4),lam[:2].ravel())))
 print('joint contrast columns g minus zero lambdas',lam[:2]-lam[2:])
arr=[];seen=set();tags=[]
for group in [[zero],[i for i in range(zero) if rad[i]<=18],[i for i in range(zero) if rad[i]>18]]:
 for i in group:
  for j in peaks:
   p=tuple(deg[j])+(i,122-i)
   tag=orb(p)
   if tag in seen:continue
   seen.add(tag);tags.append(tag);arr.append(calc(p))
 report()
if __name__=='__main__':np.savez(folder/'cacheorbits.npz',residual=arr,lam=lam,tags=tags)
