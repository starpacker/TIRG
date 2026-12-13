"""Constrained deterministic proposal search. No noise or chain draws."""
import sys,os
sys.path.insert(0,os.path.abspath('steady'))
from kernel import *
from parity_reference import freq,mask,K
from scipy.optimize import minimize
I=np.indices((14,)*3)
modes=[p for p in np.ndindex(7,7,7) if sum((u-3)**2 for u in p)<=9]
def positive(p):return next((u>0 for u in p if u),False)
ks=np.array([np.array(p)-3 for p in modes if positive(np.array(p)-3)])
phase=np.einsum('bi,ijkl->bjkl',ks,I)*np.pi/7
basis=np.concatenate((np.ones((1,14,14,14)),np.cos(phase)*2**.5,np.sin(phase)*2**.5)).reshape(123,-1)
def field(v):return fft((v@basis).reshape(1,14,14,14))
def val(v,E,h,g,check=False):
 z=field(v);b,f,H=mix_front(z)
 q=.5*dot(z,z*freq);a=H-q
 R=np.sqrt(2*E/(q+np.sqrt(q*q+4*E*a)))
 x=z*R;b,f,H=mix_front(x)
 y=x+h*(b+g*f);c,_,Hy=mix_front(y)
 r=y-x-h*b;s=x-y-h*c
 L=H-Hy+(dot(r,r)-dot(s,s))/(4*h)
 def Hess(x,w):return freq*w+fft(.5*ifft(x)**2*ifft(w))
 p=-b+(-r+h*Hess(x,r)-s)/(2*h)
 w=c+(r+s-h*Hess(y,s))/(2*h)
 Fstar=-2*np.sum(1j*K*fft(ifft(1j*K*x[:,None])*ifft(w)[:,None]),axis=1)
 grad=p+w-h*Hess(x,w)+g*h*Fstar
 grad=R*(grad-b*dot(grad,x)/dot(b,x))
 if check:
  assert abs(H[0]-E)<1e-7
  t=evaluate(x,y,h,True)[0]
  assert abs(t[0]-L[0])<1e-7
 return L[0],basis@ifft(grad).ravel()/14**3
if __name__=='__main__':
 for j in range(4):
  v=np.cos(np.arange(123)*(j+.7));d=np.sin(np.arange(123)+j)
  f=lambda z:val(z,11700,.001,.02,True)
  eps=1e-5
  e=(f(v+eps*d)[0]-f(v-eps*d)[0])/(2*eps)
  print('grad',e,d@f(v)[1]);assert abs(e-d@f(v)[1])<1e-5
 for h in [.001,.0005]:
  for E in [1000,4000,8000,11999,12000*(.001/h)**.2-1] if h<.001 else [1000,4000,8000,11999]:
   for j in range(8):
    v=[np.cos(np.arange(123)*1.21),np.sin(np.arange(123)*2.171),basis[:,0],np.eye(123)[0],np.eye(123)[4],np.ones(123),np.cos(np.arange(123)*4.3),basis[:,0]-basis[:,674]][j]
    v=v/np.linalg.norm(v);g=(-1)**j*.02
    q=minimize(lambda z:val(z,E,h,g),v,method='L-BFGS-B',jac=True,options={'maxiter':140,'ftol':1e-12})
    F=val(q.x,E,h,g,True)[0]
    print(h,E,j,g,q.nit,q.success,F,flush=True)
