from precondition import *
d=np.load(out/'cachepair.npz');u=d['u'];v=d['v'][:,:4]
a=defaultdict(list)
for i,c in enumerate(xyz[u].sum(1)):a[tuple(-c)].append(i)
ids=[];values=[]
for c,ix in a.items():
 z,h=zip(*tuples(2,c))
 for b in np.array_split(ix,1+len(ix)*len(z)//8000):
  pts=np.column_stack((np.repeat(u[b],len(z),axis=0),np.tile(z,(len(b),1))))
  ids.append(canon(pts))
  values.append(np.repeat(v[b],len(z),axis=0)*np.tile(h,len(b))[:,None])
z,inv=np.unique(np.concatenate(ids),return_inverse=True)
V=np.stack([np.bincount(inv,weights=w) for w in np.concatenate(values).T],axis=1)
for r in np.array_split(np.arange(len(z)),1+len(z)//4000):
 p=z[r,None]//(128**np.arange(8))%128
 V[r]*=np.sqrt(norm(p))[:,None]
f=np.load(out/'gram.npz')
B=f['8'][:4,:4]
print(len(z),np.sqrt((V.T@V).diagonal()/B.diagonal()))
assert np.linalg.eigvalsh(B-V.T@V).min()>0
np.savez(out/'cachecross.npz',z=z,V=V)
