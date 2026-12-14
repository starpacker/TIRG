from factor import *
idx,A,B=load(5)
x,n,r,T=edge(idx)
m0=np.zeros((7,19,19,19),dtype=np.int64)
m0[0,0,0,0]=1
for v in P:
 for j in range(1,7):m0[j]+=np.roll(m0[j-1],v,axis=(0,1,2))
for j in range(1,7):
 u=decode(x) if j==6 else np.array([p for p in idx if len(p)==j])
 total=0
 for v in np.array_split(u,min(len(u),128)):
  a=np.sort(act[:,v],axis=2)
  total+=sum(48//np.all(a==a[0],axis=2).sum(0))
 print(j,len(u),total,m0[j,0,0,0])
 assert total==m0[j,0,0,0]
