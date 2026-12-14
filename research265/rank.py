from edge import *
idx,Y,h,z=dual(5)
x,n,r,T=edge(idx)
u=decode(x)
R=T@Y.T
f=n*((R*R)@h)
order=np.argsort(-f)
print(len(f),np.bincount((u==zero).sum(1),f)/f.sum())
for j in order[:10]:print(f[j]/f.sum(),[P[k] for k in u[j]])
for k in [10,100,500,1000,2000,5000,10000,20000]:
 j=order[k:]
 print(k,.471*np.exp(m*m/2)*h@np.sqrt(n[j]@(R[j]**2)))
