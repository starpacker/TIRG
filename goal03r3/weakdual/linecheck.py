"""Independent complex FFT check of all polynomial coefficients and gate branches."""
import weakline as l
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

 # Centered quadratic d and exactly centered Q0 control.
 dr=l.radial
 rho=K+2.67010586735269
 dx=(x*x[:,::-1]-1/rho)@dr.T
 dy=(y*y[:,::-1]-1/rho)@dr.T
 dgrad=2*y[:,None]*dr[None,:64]
 dA=(x+y)[:,None]*dr[None,:64]
 M=x-.001*G
 BM=base(M)[2]
 BM[:,61]+=.002*.02*K.sum()
 expA=(grad(x)+4*grad((x+M)/2)+grad(M))/6
 expA[:,:,61]+=.002*l.lap[:64]/6
 ctrl=dot(rho*x,B-BM)+.5*dot(rho*(y-M),B)-ddot((rho*x)[:,None],A-expA)+2*l.lap[:64]*(y-M)[:,61,None]/3
 rows=[]
 for g,alpha in [(0,0),(0,1),(1,1)]:
  b=ddot(A,(g*J-G)[:,None])+l.lap[:64]*(x[:,61,None]+2*y[:,61,None])/3
  db=ddot(dA,(g*J-G)[:,None])+2*dr[:64].sum(1)
  b0=.5*dot(G+H-g*J,B);bx=.5*dot(g*J,F)
  b1=-.5*(.001*dot(B,HF)+dot(DB,x-y+.001*H))
  b2=.0005*dot(B,DB)
  signed=[]
  for s in [1,-1]:

   def wh(u,d):
    z=l.ztime
    return 1+s*u+(u*u-z)/2+s*(u**3-3*z*u)/6+(u**4-6*z*u*u+3*z*z)/24+d
   w=wh(u,dx)
   wy=wh(v,dy)[:,:64]
   z0=l.ztime[:64]
   total=db.copy()
   nodes,weights=np.polynomial.legendre.leggauss(2)
   for t,beta in zip((1+nodes)/2,weights/2):
    u0=U+t*(V-U)
    dv=s+u0+s*(u0*u0-z0)/2+(u0**3-3*z0*u0)/6
    d2=1+s*u0+(u0*u0-z0)/2
    total+=beta*(b*dv+2*t*d2*ddot(A,gy))
   slope=s+V+s*(V*V-z0)/2+(V**3-3*z0*V)/6
   gyF=slope*D+ddot(dgrad,B[:,None])
   pref=s+U+s*(U*U-z0)/2+(U**3-3*z0*U)/6
   for r in range(4):
    t=b0*py[r]
    if r>=1:t+=b1*py[r-1]
    if r>=2:t+=b2*py[r-2]
    total+=s**(r+1)/(r+1)*(t*wy-py[r]*gyF-px[r]*bx*w[:,:64])
   signed.append(-np.diff(w,axis=1)+.001*alpha*total-.00094*pref*ctrl)
  rows.append(np.stack(((signed[0]-signed[1])*.5,(signed[0]+signed[1])*.5),1))
 return np.stack(rows,2)
def check():
 
 trial=l.Full(.83,t=np.arange(64),quadratic=.9)
 ts=np.r_[np.arange(64),127]
 l.cubic=trial.W[l.galerkin.ix[l.x,l.y]][:,ts]
 l.ztime=trial.z[ts];l.radial=trial.radial[:,ts].T
 l.diag=trial.D[ts];l.lap=2*trial.lap[ts]
 tmp,fn=l.prepare(simd=True)

 rng=np.random.default_rng(1856254)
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
  circle=np.exp((2j*np.pi/48)*np.arange(48))[:,None]*r
  val=evalpoly(x+circle*dx,y+circle*dy)
  co=fft.fft(val,axis=0)/48
  check=np.sqrt(np.mean(abs(co)**2,axis=-1)).transpose(1,2,0)
  diff=np.abs(check[:,:,:35]-np.sqrt(row[i])*r**np.arange(35))
  assert diff.max()<1e-11
  assert check[:,:,35:].max()<1e-11
  print('circle',i,diff.max(),check[:,:,35:].max())
 l.close(tmp,fn)
if __name__=='__main__':check()
