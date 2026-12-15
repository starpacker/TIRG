"""Directional Taylor diagnostics for uniform Gaussian enlargement."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'goal03r15'))
from envelope import *
zscale=q[:,None]**(-.5)*q[None,:]**(-.5)
eps=.06
lam=.00165
def jet(z,compare):
 N,R=compare(z)
 a=case(z,N,R,L[3])
 Y,Z,p,T=blocks(z,N,R,a,L[3],lam,1.)
 B=np.diag(k+1)+.5*spec(physical(z)**2)[D]-.02*mult(k*z)
 ZE=(Z-eps*B)/(1-eps)
 return np.concatenate([p/np.sqrt(q),R/np.sqrt(q),((Y-np.diag(.3*T))*zscale).ravel(),((ZE-np.diag(T/1.2))*zscale).ravel()])
xs=np.array([0,1,-1,2,-2,.5,-.5])
V=np.linalg.inv(xs[:,None]**np.arange(7))
def measure(z,v,compare):
 y=V@np.stack([jet(z+x*v,compare) for x in xs])
 p,R=np.linalg.norm(y[:,:246].reshape(7,2,123),axis=2).T
 M=y[:,246:].reshape(7,2,123,123)
 Y,Z=np.linalg.eigvalsh(M.transpose(1,0,2,3))
 return np.r_[p,R[:-1],Y[0,0],abs(Y[1:5]).max(1),Z[0,0],abs(Z[1:3]).max(1)]
if __name__=='__main__':
 rng=np.random.default_rng(89058242)
 compare=noise(1+.4*k)
 results=[]
 for j in range(int(sys.argv[1])):
  results.append(measure(gsample(rng),gsample(rng)-mean,compare))
  if j in (4,19,49,99) or j%250==249:
   out=np.array(results)
   print(j+1,np.round(out.mean(0),4),np.round(out.max(0),4),out[:,[13,18]].min(0),flush=True)
   np.save(root/'jets.npy',out)
