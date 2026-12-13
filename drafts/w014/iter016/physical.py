"""Independent real-space directional tests and full hidden Gaussian, 117 real coordinates."""
import sys,os
sys.path.insert(0,os.path.abspath('prior'))
os.chdir('prior')
from stress import *
from direction_paired_field import capture
from hashlib import sha256
from parity_reference import k2
paths,yy,var=capture(.02,8)
assert sha256(np.concatenate(yy).tobytes()).hexdigest()=='a4fe3f6ca81173332f1a335adc518513b2cfc0f18b9e59224d5939858ba139c6'
lab=np.vstack((np.zeros((1,3),int),ks,ks))
vis=np.array([(k[0]==1 and k[2]==0 and 0<=k[1]<=2) for k in lab])
assert vis.sum()==6
Z=basis[~vis]
def row(j):
 return np.flatnonzero(np.all(lab==[1,j,0],axis=1))[0]
P,V,W=[np.sqrt(2)*basis[row(j)] for j in range(3)]
def proj(x):
 return x@basis.T/14**3
def grad(x):
 return ifft(1j*K*fft(x.reshape(-1,14,14,14))[:,None]).reshape(len(x.reshape(-1,14**3)),3,-1)
def H6(x):
 return -np.sum(proj(x**3)**2,axis=-1)/144
def W5(x):
 return np.sum(proj((grad(x)**2).sum(1))*proj(x**3),axis=-1)/600
# quadratic form -Q(z) = 1/16 ||Pi(v^2 z)||^2 + (1/8) <v^2,z^2>
L=proj(Z*V**2)
R=L@L.T/8+L@proj(Z).T/4
# full Hessian. D_i = [2 <grad v grad i, Pi v³>+3 <Pi grad v²,v² i>]/600
Dv=grad(V);Dz=grad(Z)
d=(2*proj((Dv*Dz).sum(1))@proj(V**3)+3*L@proj((Dv**2).sum(1))[0])/600
c=2/50*(proj((grad(P)*Dz).sum(1))@proj(W)-proj((grad(W)*Dz).sum(1))@proj(P))
x=np.linalg.solve(R,d)
print('spectrum',np.linalg.eigvalsh(R)[[0,-1]],'mean',[(list(k),r) for k,r in zip(lab[~vis],x) if abs(r)>1e-10])
assert np.min(np.linalg.eigvalsh(R))>0 and abs(-c@x-1296/625)<1e-11
print('pairing',-c@x)
# leading fluctuation of the Stratonovich circulation
a=proj((Dv**2).sum(1))[0]/50
b=proj((Dv*Dz).sum(1))@proj(V)/50
print('Girsanov action, variance gain',a@a/4,np.sum((a[~vis]-b)**2)/4)
# archived mixed orientation
for k,(X,A,U,F,S) in enumerate(paths):
 tests=[]
 for j in range(64):
  z0,_,_=mix_front(X)
  Y=X+.001*z0+np.sqrt(.002)*A[j]
  take=U[j]<evaluate(X,Y,.001)[0]
  X=np.where(take[:,None,None,None],Y,X)
  if j+1 in (48,52,56,60,64):tests.append(X)
 film=np.stack([g[(slice(None),*ix)] for g in tests],1)
 assert np.max(abs(film-F))<1e-11
 x=proj(ifft(np.concatenate(tests)).reshape(-1,14**3))[:,~vis]
 h=x@Z
 # coefficient of L^4 in each full high-degree field expression
 lin=np.arange(-3,4,dtype=float)
 transform=np.linalg.inv(np.vander(lin,7,increasing=True))[4]
 H=0;M=0;A=0
 for u,coef in zip(lin,transform):
  f=h+u*V+P+W
  H+=coef*(H6(f)-H6(np.array([u*V+P+W]))[0])
  M+=coef*W5(f)
  A+=coef*(H6(h+u*P)-H6(np.array([u*P]))[0])
 err=abs(H+.5*np.sum(x*(x@R),1));dif=abs(M-x@d)
 assert max(err.max(),dif.max())<1e-9
 for i in range(4): print(k*4+i,'max Q,D errors',err[i::4].max(),dif[i::4].max())
