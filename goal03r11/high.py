"""Upper tests on a hypothetical high-sector coercivity constant."""
from link import *
from scipy.sparse.linalg import eigsh
def run():
 op,t,a=build()
 b=782
 s=1/np.sqrt(t[b:])
 seed=np.cos(np.arange(len(s)))
 for x in (0.,2.25,2.5,3.,-2.,-5.,5.,7.,-7.):
  def H(v):return s*((r*r*x*x/4-r/2-1)*s*v-op(x,np.r_[np.zeros(b),s*v])[b:])
  u,v=eigsh(LinearOperator((len(s),)*2,matvec=H),k=1,which='SA',tol=1.e-4,v0=seed)
  y=v[:,0]
  print('x, upper, residual, w5, effective rate',x,u[0],np.linalg.norm(H(y)-u[0]*y),sum(y[:a-b]**2),1/np.dot(s*y,s*y),flush=True)
if __name__=='__main__':run()
