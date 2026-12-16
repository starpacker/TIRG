"""Compressed cubic coefficients of u for t=0..64, including Wick centering."""
from compare import *
from scipy import fft
from pilot import space,spec
x,y,_,zz,_=force.tables[1].T
sel=zz>=0
x,y,z=x[sel],y[sel],122-zz[sel]
tri=np.column_stack((x,y,z))
coeff=0.
for I,J,L in ((x,y,z),(x,z,y),(y,z,x)):
 coeff=coeff+.01*h*q[L]*(K[I]+K[J]-K[L])*a[I]*a[J]/3
ar=a[x]*a[y]*a[z]
times=np.arange(65)
cubic=(coeff/(1-ar))[:,None]*(1-(1-lam*(1-ar))[:,None]**times)
mult=1+(x!=y).astype(float)
p=np.where(z==61,1/q[x],0)
# The diagonal contractions in the full ordered sum are repeated 3 times.
linear=np.sum(.02*K/q)*(h*q[61]/(1-a[61]))*(1-(1-lam*(1-a[61]))**times)
third2=6*np.sum(mult[:,None]*cubic**2/(q[x]*q[y]*q[z])[:,None],0)
ztime=linear**2/q[61]+third2
diag=linear-3*(p*mult)@cubic
lap=6*((z==61)*mult)@cubic
# directional L^2 constants
def aggregate(r,idx):return np.bincount(idx,r,minlength=123)
def global2(c):
 return np.sqrt(aggregate(mult*9*c*c/(q[x]*q[y]),z).max())
def hessq(c):
 return aggregate(36*c*c/q[x],y)+aggregate(36*c*c/q[y]*(x!=y),x)
def hessqq(c):
 return aggregate(36*c*c/q[x]/q[z],y)+aggregate(36*c*c/q[y]/q[z]*(x!=y),x)
def grad(X,c):
 Y=(X[:,x]*X[:,y])*(3*mult*c)[None,:]
 out=np.zeros(X.shape,complex)
 for i,j in enumerate(z):
  out[:,122-j]+=Y[:,i]
 return out
def value(X,t):
 return diag[t]*X[:,61].real+(X[:,x]*X[:,y]*X[:,z]).real@(mult*cubic[:,t])
if __name__=='__main__':
 import odd
 from scipy.linalg import svd
 X=aux(np.random.default_rng(31412142),128)/np.sqrt(q)
 print('u check',abs(odd.score(X)-np.column_stack([value(X,t) for t in np.r_[T,T+1]])).max())
 print('z check',abs(odd.z-ztime[np.r_[T,T+1]]).max())
 print('lap check',abs(2*odd.C[odd.k==61].sum(0)-lap[np.r_[T,T+1]]).max())
 print('coeff',cubic.min(),cubic.max(),global2(cubic[:,64]))
 print('spectrum',svd(cubic,compute_uv=False)[:16])
 print('diag',diag[::8],'lap',lap[::8])
 for i in [1,4,16,63]:
  c=cubic[:,i]
  g=grad(X,c)
  g[:,61]+=diag[i]
  print(i,'hs',np.mean(abs(X)**2@hessq(c))**.5,np.mean(abs(X)**2@hessqq(c))**.5,'grad',norm(g).mean()**.5)
