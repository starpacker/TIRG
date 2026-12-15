"""Gaussian enlargement templates for all displacements. Production constants unless pilot flag given."""
from fast import *
from scipy.linalg import eigh
lam=.00165
T=lamT/lam
def n2():
 t=mx.p4
 y=q[t]
 A=.25*y.sum(1)/((1+.4*k[t]).__mul__(y).sum(1)+y.sum(1)**2-(y*y).sum(1))
 return np.bincount(t[:,3],weights=4*A**2/q[t[:,2]])
dn=n2()
omega=np.isin(k,L[3])
def lown(A):
 return eigh(A,subset_by_index=(0,0),eigvals_only=True)[0]
def make(z,N,pilot=0):
 zm=mult(z)
 H=der(z)
 v=H@z/(2*rate*lam)
 prim=np.diag(1+k-.0006*k*k)-.02*Kdiff*zm
 D=prim-np.diag(.00015*k*k+T/1.2)
 first=prim-H/(2*lam)+(.01*Kdiff-.015*sumK)*mult(v)-(convolve@np.outer(v,v).ravel())[globals()['D']]/6
 Y=first-2*N@N-np.diag(dot(N,N)+.3*T+0*k)
 vm=abs(v).sum()
 # derivative of v in the gaussian metric
 dv=.068*np.linalg.norm((z*np.sqrt(q))[omega])
 nm=np.linalg.norm(N)
 nr=.058+np.sqrt(abs(z-mean)**2@dn)
 if pilot==2:nr=np.sqrt(.077**2+abs(z-mean)**2@dn)
 if pilot==1:
  nr+=.019
  dv=np.linalg.norm(H/np.sqrt(q),axis=1).sum()/(rate*lam)
 return D,Y,np.array([vm,dv,nm,nr])
def dshift(d):
 return .02*d*(np.where(k==0,2.,0.)+2.029*k)
def yshift(d,parts,pilot=0):
 vm,dv,nm,nr=parts
 w=d*(dv+(.032 if pilot==1 else .034)*d)
 l=d*(nr+(.059 if pilot else .0201)*d)
 return dshift(d)+.095*d*q*omega+w*(.02*k+.81)+(2*vm+w)*w/6+3*(2*nm+l)*l
def evaluate(z,N,pilot):
 m,y,parts=make(z,N,pilot)
 return np.r_[parts,[lown(m-np.diag(.16*q+.24+dshift(d))) for d in [3.,4.,5.]],[lown(y-np.diag(.14*q+yshift(d,parts,pilot))) for d in [0.,1.,1.5,2.,2.5]]]
if __name__=='__main__':
 rng=np.random.default_rng(812266)
 f=fast_noise()
 pilot=int(sys.argv[2])
 assert pilot in (1,2)
 data=[]
 for j in range(int(sys.argv[1])):
  z=gsample(rng)
  data.append(evaluate(z,f(z)[0],pilot))
  if j in (19,199,999) or j%2000==1999:
   print(j+1,np.round(np.mean(data,0),4),np.round(np.max(data,0),4),np.round(np.min(data,0),4),flush=True)
   np.save(Path(__file__).with_name('shift2.npy' if pilot==2 else 'shift.npy'),data)
