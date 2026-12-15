"""Static Gaussian-only screen at one quartic test; retain failures."""
from envelope import *
def sample(size):
 rng=np.random.default_rng(470153)
 compare=noise(1+.4*k)
 result=[]
 K=L[3];lam=.00165
 for j in range(size):
  z=gsample(rng)
  N,R=compare(z)
  arm=case(z,N,R,K)
  g=arm[-1](z)/arm_rate
  B=blocks(z,N,R,arm,K,lam,1.)
  v=bound(B,R,1.)
  p=B[2]
  result.append([*v,dot(N,N),dot(p,p/q),dot(g,N@N),z[61].real,dot(z,z),dot(R,R/q)])
  if (j+1)%100==0:print(j+1,np.mean(result,0)[:7],np.nanmin(result,0)[:3],np.nanmax(result,0)[3],np.isnan(result).sum(),flush=True)
 y=np.array(result)
 assert np.isfinite(y).all()
 print('naive',float(forcing(K))+lam*np.mean(y[:,3]+y[:,4])-y[:,6].mean())
 np.savez(here/'sample.npz',y=y)
arm_rate=sum(L[3])+3*float(r)
if __name__=='__main__':sample(int(sys.argv[1]))
