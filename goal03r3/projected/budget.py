from precondition import *
from edge import edge,decode
ix,_,_=load(5)
x,n,_,_=edge(ix);deg=decode(x)
d=np.load(out/'gram.npz');y=d['y']
Z=np.stack([np.load(root/f'goal03r2/cacheact{i}.npz')['z'][:,len(ix):] for i in (1,2)]).reshape(4,-1)
pay=n*(q[deg]*forces()[1][deg]).sum(1)
def test(z):
 a=pay*z**2
 print('full unsym',np.sqrt(a.sum()*56),'support',[(k,np.sqrt(np.sort(a)[:-k].sum()*56)) for k in [5,50,500,5000,50000]])
for j in (0,2):test(Z[j]/y[j])
# all eighth-degree terms factor through five residual legs and one cubic
pts=np.array([p for p,_ in tuples(4,(2,2,0))])
W=np.array([np.load(root/f'goal03r2/cacheact{i}.npz')['t'][-len(pts):] for i in (1,2)])
U=(H[1,0,0],H[1,2,0]);V=(H[1,1,0],)*2
ids=[];vals=[]
for j in range(6):
 ids.append(np.concatenate([canon(a) for a in np.array_split(np.delete(deg,j,1),80)]))
 vals.append(Z.T)
for j in range(4):
 for l,pair in enumerate((V,U)):
  u=np.column_stack((np.delete(pts,j,1),np.broadcast_to(122-np.array(pair),(len(pts),2))))
  ids.append(canon(u))
  a=np.zeros((len(u),4));a[:,1::2]=(1-2*l)*W[:,:,l].T
  vals.append(a)
u,t,C=group(ids,vals,5)
k=np.array([H[tuple(-a)] for a in xyz[u].sum(1)])
wt=56*t*forces()[1,k]
A=C.T@(C*wt[:,None])
v=np.linalg.solve(A,y)
print(len(u),'joint best',1/np.sqrt(v@y),v/v[0])
for j in (0,2):
 a=slice(j,j+2);v2=np.linalg.solve(A[a,a],y[a]);print(j,1/np.sqrt(v2@y[a]),v2/v2[0])
scale=(C*C*wt[:,None]/y**2).sum(1)
o=np.argsort(-scale)
for i in (100,500,1000,2000,5000,10000,20000,40000):
 r=o[i:]
 print(i,np.sqrt(wt[r]@(C[r]**2))/np.abs(y))
np.savez(out/'cache5.npz',u=u[o],C=C[o],k=k[o],wt=wt[o],y=y)
