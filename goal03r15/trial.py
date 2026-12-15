from mixed import *
def run(m):
 rng=np.random.default_rng(20261215)
 X=1+.4*k
 compare=noise(X)
 for j,K in enumerate([L[3],L[4]]):
  ls=([.001,.00125,.0015,.00175,.002,.0025,.003] if j==0 else [.004,.005,.006,.007,.008,.01,.012])
  vals=[]
  for i in range(m):
   z=gsample(rng)
   N,R=compare(z)
   arm=case(z,N,R,K)
   v=[]
   for lam in ls:
    base,fun=objective(z,N,R,arm,lam,i==0)
    result=minimize(fun,np.zeros(123),jac=True,method='L-BFGS-B',options=dict(maxiter=80,ftol=1.e-12))
    v.append([base,-result.fun*lam,dot(N,N),dot(R,R/q),arm[0],np.linalg.norm(result.x)])
   vals.append(v)
   if (i+1)%20==0:print(K,i+1,np.mean(vals,0)[:,1],flush=True)
  a=np.array(vals)
  print(K,ls)
  print('mean',a.mean(0))
  print('max',a.max(0))
  print('optimistic baseline',float(forcing(K))+np.array(ls)*a[0:,0,2].mean()+a[:,:,1].mean(0))
  np.savez(here/f'screen{j}.npz',lam=ls,raw=a)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 100)
