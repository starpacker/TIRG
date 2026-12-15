"""Separate reversible drift translation from reversible readout matching."""
from camera import *
def compute():
 d=np.load(here8/'camera.npz')
 V=d['G']; old=d['T']
 probes=[probe(v) for _,v in sorted(possible().items())]
 Z=np.zeros((3,5,2))
 for k in sorted(set.union(*[set(d) for d in probes])):
  W=np.array([d.get(k,np.zeros(625)) for d in probes])
  for i,x in enumerate([-1,0,1]):Z[i]+=W@calc(k,x)
 np.testing.assert_allclose(Z[1],old,atol=1e-16,rtol=0)
 assert abs(Z[2]+Z[0]-2*Z[1]).max()<1e-15
 assert abs(Z[2,:,1]-Z[0,:,1]).max()<1e-15
 T=np.column_stack((old,(Z[2,:,0]-Z[0,:,0])/2))
 w=np.linalg.solve(np.linalg.cholesky(V),T)
 dot=w.T@w
 u=np.linalg.solve(V,T)
 inv=np.linalg.inv(dot)
 dual=u@inv
 print('gg gp gm',T)
 print('raw whitened scales',np.sqrt(dot.diagonal()))
 print('white cosine',dot/np.sqrt(np.outer(dot.diagonal(),dot.diagonal())))
 print('singular',np.linalg.svd(w,compute_uv=False))
 print('partial information retained',1/(dot.diagonal()*inv.diagonal()))
 print('separate unit-response SD',np.sqrt(inv.diagonal()))
 print('separate nominal g^2 or equal product proxy',2*.02**4/inv.diagonal())
 print('three-row determinant',np.linalg.det(T[:3]))
 np.testing.assert_allclose(dual.T@T,np.eye(3),atol=2e-10,rtol=0)
 np.savez(here8/'mix.npz',T=T,dual=dual)
if __name__=='__main__':compute()
