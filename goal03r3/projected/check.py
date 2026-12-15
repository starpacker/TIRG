from precondition import *
f=np.load(out/'gram.npz')
p=f['p'];X=f['X'];y=f['y']
ref=np.load(root/'goal03r2/extended.npz')
print('ref',abs(ref['residual'][:,:2].reshape(-1,4)-X[:,:4]).max())
assert len(np.unique(canon(p)))==len(p)
V=sum(f[str(i)] for i in range(4,11))[:4,:4]
x=np.linalg.solve(V,y)
print('joint',x/x[0],y)
# direct row comparison incl higher degrees
inds=[0,72,2491,3850]
u=p[inds];b=np.eye(len(u))
G=form(u,b)
M=norm(u)
a=defaultdict(lambda:np.zeros(len(u)))
for j,z in enumerate(u):
 for t,(l,h) in row(tuple(z),10).items():
  a[t][j]=((l+.02*h)/q[z].sum()+(tuple(z)==t))/np.sqrt(M[j])
 cache.clear()
for k in sorted(G):
 c=np.array([v*math.sqrt(math.prod(math.factorial(t.count(i)) for i in set(t))/q[list(t)].prod()/len(set(map(tuple,np.sort(act[:,t],axis=1).tolist())))) for t,v in a.items() if len(t)==k]).reshape(-1,len(u))
 D=G[k]-c.T@c
 print(k,len(c),abs(D).max(),np.linalg.eigvalsh(D)[0])
 assert np.linalg.eigvalsh(D)[0]>-1e-12
 if k<8:assert abs(D).max()<1e-12
