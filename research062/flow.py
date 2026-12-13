from pathlib import Path
import sys,numpy as np,runpy
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root/'research060'))
import modes as md
z=runpy.run_path(str(root/'research020/reflect.py'))
from parity_reference import mix_front,dot,d
from posterior_smoothing import ix
q=np.array([10.,19.,46.])
def factors(x):
 w=x[(slice(None),*ix)][:,None,:]*np.sqrt(q)
 a=(1-d*q)**np.arange(17)[:,None]
 D=1+(q*z['v']+2*d*q*(1-a*a)/(1-(1-d*q)**2))/2
 L=a*w/D
 p=np.exp(.5*(1-abs(a*w)**2/D))/D
 return p[:,:,2]*L[:,:,2],(p[:,:,0]*p[:,:,1]*L[:,:,0]*L[:,:,1].conj()**2)/(2*np.exp(-.5))
def trial(X):
 x=np.stack([X[:,i,j,k] if k>=0 else X[:,-i,-j,-k].conj() for i,j,k in md.modes],axis=1)
 w=(x[:,md.i]*x[:,md.j]*x[:,md.k]).real-x[:,md.zero,None].real*md.trace
 l=.02*(-np.expm1(-.048))*md.mu*x[:,md.zero].real
 return np.array([np.zeros(len(x)),l,l+.02*(w@(md.sym*(-np.expm1(-.048*md.omega))/md.omega))])
def odds(X,Y,f,F):
 t=.01*dot(F,Y-X-d*f)
 A=1e-7*dot(F,F)
 return np.where(A<=.04,t,0),np.where(A<=.04,A,0)
rows=[]
for k,(X,Z,U,film,S) in enumerate(z['paths']):
 for n in range(64):
  f,F,H=mix_front(X)
  y=X+d*f+np.sqrt(2*d)*Z[n]
  r,R,J=mix_front(y)
  A=H-J+(dot(y-X-d*f,y-X-d*f)-dot(X-y-d*r,X-y-d*r))/(4*d)
  alpha=np.exp(np.minimum(0,A))
  t,L=odds(X,y,f,F)
  u,B=odds(y,X,r,R)
  p=trial(X);q0=trial(y)
  a,b=factors(X);c,e=factors(y)
  geom=((a[:,:16]*e[:,15::-1]-c[:,:16]*b[:,15::-1]).real.sum(1))/4
  diff=np.exp(-L)*(np.cosh(t)+p*np.sinh(t))-np.exp(-B)*(np.cosh(u)+q0*np.sinh(u))
  direct=sum(((1+s*p)*np.exp(s*t-L)-(1+s*q0)*np.exp(s*u-B))/2 for s in [-1,1])
  assert max(abs(diff-direct).ravel())<2e-15
  for i in range(4):rows.append([4*k+i,n,alpha[i],geom[i],*diff[:,i],*(alpha[i]*geom[i]*diff[:,i])])
  X=np.where((U[n]<np.minimum(0,A))[:,None,None,None],y,X)
v=np.array(rows)
np.savetxt(here/'edge.csv',v,delimiter=',')
print('mean',v[:,-3:].mean(0),'rms',np.sqrt((v[:,-3:]**2).mean(0)))
print('range',v[:,-3:].min(0),v[:,-3:].max(0))
