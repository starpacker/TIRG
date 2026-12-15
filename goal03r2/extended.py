from sectors import *
def combined():
 D=np.array(arr)[:,:2].reshape(len(arr),4)
 R=D.T@D
 v=(lam[:2]-lam[2:]).ravel()
 x=np.linalg.solve(R,v)
 print('orbits, min ratio, joint coefficients',len(arr),1/math.sqrt(x@v),x/x[0],flush=True)
 return x
def targets(x,count):
 # include large potential Cauchy directions, expanded by all cubic splittings
 z=x@Z[:2].reshape(4,-1)[:,len(ix):]
 for k in np.argsort(-pay*z*z)[:count]:
  u=tuple(deg[k])
  for j in set(u):
   v=list(u);v.remove(j)
   for tri,r in tuples(3,P[j]):
    if q[list(tri)].prod()>30000:continue
    t=tuple(v)+tri
    a=tuple(min(map(tuple,np.sort(act[:,t],axis=1).tolist())))
    if a in seen:continue
    seen.add(a);tags.append(a);arr.append(calc(t))
for count in (5,20,50):
 targets(combined(),count)
 xopt=combined()
 if xopt@(lam[:2]-lam[2:]).ravel()<.89:break
assert len(set(tags))==len(arr)==3892
np.savez(folder/'cacheextended.npz',residual=arr,lam=lam,tags=tags)
ref=np.load(folder/'extended.npz')
assert np.allclose(ref['residual'],arr,atol=2e-18,rtol=2e-7)
assert np.allclose(ref['lam'],lam,atol=2e-16,rtol=2e-7)
print('rebuild vs archive max abs',abs(ref['residual']-arr).max(),abs(ref['lam']-lam).max())
