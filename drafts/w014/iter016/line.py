"""Direct Stratonovich polynomial audit on smooth deterministic test functions.
No new paths. Same fields from the frozen records at their fixed first frame."""
from physical import *
def force(X):return proj((grad(X)**2).sum(1))/50
def integral(frames):
 # force quadratic along each segment, Simpson exact
 A,B=frames[:-1],frames[1:]
 return np.sum((force(A)+4*force((A+B)/2)+force(B))*proj(B-A))/12
def vertices(z,L,s=1):
 return z+np.array([P*0,L*V+s*W-P/8,P,L*V-s*W-P/8,P*0])
z=ifft(tests[0][0:1]).reshape(-1,14**3)
z=proj(z)[:,~vis]@Z
for L0 in (0,.2,1.,3.):
 y=vertices(z,L0)
 f=integral(y)
 assert abs(f+.5*c@proj(z)[0,~vis])<2e-12 and abs(f+integral(y[::-1]))<1e-12
 print('circulation',L0,f)
# Direct high power derivative without integration by parts.
m=lab[~vis]
G=np.array([Z[np.where(np.all(m==k,axis=1))[0][0]] for k in ([0,0,0],[2,2,0],[1,-2,0])])
Zg=np.array([0.,1.,3.,-1.,2.])
ell=np.array([0.,1.,0.,1.,0.])
# stochastic leading amplitude term shape, on smooth variations
for j,g in enumerate(G):
 def derivative(L):
  y=vertices(z,L)
  def val(e):return integral(y+e*Zg[:,None]*g)
  return (8*(val(1)-val(-1))-(val(2)-val(-2)))/12
 lhs=(derivative(1)+derivative(-1)-2*derivative(0))/2
 av=(ell[1:]**2+ell[:-1]**2+ell[:-1]*ell[1:])/3
 # B(v)-DB(v)^*v/2 at v=e_q+e_-q =(.72,-1.08,-1.08) in complex coordinates
 rhs=np.dot(av,np.diff(Zg))*(.72 if j==0 else -1.08*np.sqrt(2) if j==1 else 0)/2
 print('perturbation',j,lhs,rhs)
 assert abs(lhs-rhs)<1e-11
