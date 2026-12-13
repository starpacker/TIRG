from psd import *
ds=sorted(orbits)
bs=list(map(int,open('grad.txt')))
assert len(bs)==len(ds)
def beta(z):return bs[ds.index(tuple(sorted(map(abs,z))))]
cnt=0
for z in ds:
 P=[(x,sub(z,x)) for x in K if sub(z,x) in K]
 A=[]
 for x,y in P:
  row=[]
  for u,v in P:
   a=(100000-beta(z))*dot(x,y)*dot(u,v)+beta(sub(x,v))*dot(x,v)*dot(u,y)
   row.append(((1220000*(1+t(x))*(1+t(y))*(x==u)-a)<<64))
  A.append(row)
 assert np.array_equal(A,np.array(A).T)
 test(A);cnt+=orbits[z]
assert cnt==122**2
print('certified 12.2',cnt,len(ds))
K=K+[(0,0,0)]
orbits=Counter(tuple(sorted(map(abs,add(x,y)))) for x in K for y in K)
ds=list(product(range(7),repeat=3));ds=[tuple(3*a for a in d) for d in ds if tuple(sorted(d))==d]
bs=list(map(int,open('l4.txt')))
assert len(bs)==len(ds)
for z in sorted(orbits):
 P=[(x,sub(z,x)) for x in K if sub(z,x) in K]
 A=[[((4500000*(x==u)-100000+beta(z)-beta(sub(x,v)))<<64) for u,v in P] for x,y in P]
 assert np.array_equal(A,np.array(A).T)
 test(A)
print('certified 45',sum(orbits.values()),len(orbits))
