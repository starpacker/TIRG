from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research322/reverse.py').read_text().split('def replay')[0])
from itertools import product
vec=np.array([p for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9])
ids={tuple(t):j for j,t in enumerate(vec)}
i,j,k=np.array([(i,j,ids[tuple(-x-y)]) for i,x in enumerate(vec) for j,y in enumerate(vec) if tuple(-x-y) in ids]).T
C=-.09*(vec[i]*vec[j]).sum(1)
q=1+9*(vec*vec).sum(1)
def coords(v):
 a,b,c=vec.T
 return np.where(c>=0,v[:,a,b,abs(c)],v[:,-a,-b,abs(c)].conj())
def signature(t):
 x=tuple(vec[t])
 if q[t]==1 or obs[x]:return ()
 return (int(t)-61,)
def key(a,b,c):
 v=signature(a)+signature(b)+signature(c)
 return tuple(sorted(t for t in v if -t not in v))
keys=[key(*p) for p in zip(i,j,k)]
universe=sorted(set(keys))
inv=np.array([universe.index(t) for t in keys])
nz=(q[i]*q[j]*q[k]>0)&(q[i]!=1)&(q[j]!=1)&(q[k]!=1)
print(len(i),len(universe),sum(nz),sum(t==() for t in keys))
def evals(x,y):
 X=coords(x);Y=coords(y)
 E=Y-X+d*q*X
 L=np.sum((X[:,i]*X[:,j])*E[:,k],0)*C
 a=np.zeros(len(universe),complex)
 np.add.at(a,inv,L)
 D=1e-7*sum(dot(mix_front(x)[1],mix_front(x)[1]))
 assert abs(L.sum().imag)<1e-10
 return [L.sum().real**2/2-D,abs(a[0])**2/2,np.sum(abs(a[1:])**2)/2,D]
vals=[]
for path in paths:
 states,W,V,E=collect(path)
 for z0 in range(4):
  x=np.array(states)[:-1,z0]
  move=np.any(x!=np.array(states)[1:,z0],axis=(1,2,3))
  e=np.array([f[z0] for f,r in E])
  y=x+d*mix_front(x)[0]+e
  X=np.where(move[:,None,None,None],y,x)
  Y=np.where(move[:,None,None,None],x,y)
  vals.append([evals(x[:64],y[:64]),evals(X[48:],Y[48:])])
a=np.array(vals)
np.save(root/'research327/data.npy',a)
v=(a[:,0]-a[:,1])/2
u=np.column_stack([v,v[:,1]+v[:,2]-v[:,3]])
print(u)
print(np.mean(u*u,0)**.5)
