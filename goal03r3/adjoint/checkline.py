"""Independent complex FFT check of all polynomial coefficients and gate branches."""
import line as l
import numpy as np
from scipy import fft
from scipy.sparse import csr_matrix
wave=l.force.wave
idx=tuple(wave.T)
K=l.K
def fft_phys(x):
 c=np.zeros((len(x),16,16,16),complex)
 c[(slice(None),*idx)]=x
 return fft.ifftn(c,axes=(1,2,3),norm='forward')
def proj(x):
 return fft.fftn(x,axes=(1,2,3),norm='forward')[(slice(None),*idx)]
def dd(x):
 return [fft_phys(3j*x*wave[:,i]) for i in range(3)]
def base(x):
 X=fft_phys(x)
 G=x*(K+1)+proj(X**3)/6
 F=.02*proj(sum(i**2 for i in dd(x)))
 return X,G,F
def evalpoly(x,y):
 X,G,F=base(x)
 Y,H,B=base(y)
 delta=Y-X
 J=proj((X/2+delta/3)*delta**2-.0005*fft_phys(H)*Y**2)-.001*(K+1)*H
 HF=(K+1)*B+.5*proj(Y*Y*fft_phys(B))
 DB=.04*proj(sum(i*j for i,j in zip(dd(y),dd(B))))
 def dot(x,y):return np.sum(x[:,::-1]*y,axis=1)[:,None]
 def ddot(x,y):return np.sum(x[:,:,::-1]*y,axis=2)
 sx=.5*dot(F,y-x+.001*G)
 sy=.5*dot(B,x-y+.001*H)
 ax=.00025*dot(F,F)
 ay=.00025*dot(B,B)
 def p(S,A):return [np.ones_like(S),S,S*S/2-A,S**3/6-S*A]
 px=p(sx,ax);py=p(sy,ay)
 i,j,z=l.x,l.y,l.z
 def score(x):
  return (x[:,i]*x[:,j]*x[:,z])@(l.mult[:,None]*l.cubic)+l.diag*x[:,61,None]
 def grad(x):
  r=(3*l.mult[:,None]*l.cubic[:,:64]).ravel()
  ii=np.tile(np.arange(64),len(i))*123+np.repeat(122-z,64)
  jj=np.repeat(np.arange(len(i)),64)
  op=csr_matrix((r,(ii,jj)),shape=(64*123,len(i)))
  out=(op@(x[:,i]*x[:,j]).T).T.reshape(len(x),64,123)
  out[:,:,61]+=l.diag[:64]
  return out
 u=score(x);v=score(y)
 U=u[:,:64];V=v[:,:64]
 gy=grad(y)
 A=(grad(x)+4*grad((x+y)/2)+gy)/6
 D=ddot(gy,B[:,None])
 rows=[]
 for g,alpha in [(0,0),(0,1),(1,1)]:
  b=ddot(A,(g*J-G)[:,None])+l.lap[:64]*(x[:,61,None]+2*y[:,61,None])/3
  b0=.5*dot(G+H-g*J,B);bx=.5*dot(g*J,F)
  b1=-.5*(.001*dot(B,HF)+dot(DB,x-y+.001*H))
  b2=.0005*dot(B,DB)
  signed=[]
  for s in [1,-1]:
   w=1+s*u+.5*(u*u-l.ztime)
   wy=1+s*V+.5*(V*V-l.ztime[:64])
   total=(s+.5*(U+V))*b+ddot(A,gy)
   for r in range(4):
    t=b0*py[r]
    if r>=1:t+=b1*py[r-1]
    if r>=2:t+=b2*py[r-2]
    total+=s**(r+1)/(r+1)*(t*wy-py[r]*(s+V)*D-px[r]*bx*w[:,:64])
   signed.append(-np.diff(w,axis=1)+.001*alpha*total)
  rows.append(np.stack(((signed[0]-signed[1])*.5,(signed[0]+signed[1])*.5),1))
 return np.stack(rows,2)
def check():
 tmp,fn=l.prepare()
 rng=np.random.default_rng(7591725)
 test=l.inputs(rng,8)
 row,m=fn(*test)
 scalar,meta=fn(*test[:2])
 z=evalpoly(*test[:2])
 exact=z[:,:,0]+np.exp(np.minimum(0,m[:,2]))[:,None,None]*(z[np.arange(8),:,1+(m[:,2]<0).astype(int)]-z[:,:,0])
 err=abs(scalar-exact).max()
 assert err<1e-11
 print('static scalar, SVD errors',err,fn.diff)
 for i,(x,y,dx,dy) in enumerate(zip(*test)):
  r=1.50
  circle=np.exp((2j*np.pi/32)*np.arange(32))[:,None]*r
  val=evalpoly(x+circle*dx,y+circle*dy)
  co=fft.fft(val,axis=0)/32
  check=np.sqrt(np.mean(abs(co)**2,axis=-1)).transpose(1,2,0)
  diff=np.abs(check[:,:,:29]-np.sqrt(row[i])*r**np.arange(29))
  assert diff.max()<1e-11
  assert check[:,:,29:].max()<1e-11
  print('circle',i,diff.max(),check[:,:,29:].max())
if __name__=='__main__':check()
