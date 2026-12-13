"""Deterministic fieldwise stress, no Markov or normal draws."""
from stress import *
D=np.arange(123)
V=np.vstack((np.eye(123)[:62],basis[:,::83].T,np.cos((D[None,:]+1)*np.arange(1,18)[:,None]*.7341),basis[:,::173].T-basis[:,80::173].T[:len(basis[:,::173])]))
X=fft((V@basis).reshape(-1,14,14,14))
def avg(t):return t.mean((1,2,3))
def sq(x):return dot(x,x)
def norm(x):return np.sqrt(sq(x))
def prob(x,h,g):
 L=12000*(.001/h)**.2
 b,f,H=mix_front(x)
 y=x+h*(b+g*f); c,_,Hy=mix_front(y)
 a=avg((ifft(y-x)**3)*ifft(x+y))/24+h/4*(sq(b)-sq(c))
 aa=evaluate(x,y,h)[0]; ok=(H<L-.01)
 assert np.max(abs(aa[ok]-a[ok]),initial=0)<1e-7
 v=246*h;u=ifft(y)
 N=h/4*((np.sqrt(2*h*(408471+6495*sq(y)+30.75*avg(u**4)))+np.sqrt(15*v**3)/6)**2+.75*sq(y)*v*v)
 W=N+v/4*avg(np.maximum(0,-u*ifft(y-x+h*c)))
 # energy up to norm 1, exact cubic and fourth remainder bounds
 l=avg(u**4)**.25
 top=Hy+norm(c)+.5*(82+3.36*l*l)+l*2.591**3/6+45/24
 t=np.clip(np.maximum(H,top)/L-1,0,1)
 p=np.maximum(np.exp(np.minimum(0,a)-W),1-W/(1+np.maximum(0,a)))*(a>=0)+np.exp(np.minimum(0,a)-W)*(a<0)
 return .5*(1-t)**2*(1+2*t)*np.maximum(0,p-1e-40),a,W,top/L
for h in [.001,.0005]:
 for E in [650,1000,1600,2400,4000,8000,12000,13200]:
  b,f,H=mix_front(X);q=dot(X,freq*X)/2
  x=X*np.sqrt(2*E/(q+np.sqrt(q*q+4*E*(H-q))))[:,None,None,None]
  assert np.max(abs(mix_front(x)[2]-E))<1e-7
  m=np.hstack([np.array(prob(x,h,g)) for g in [-.02,.02]])
  print(h,E,m.shape[1],'min prob, min log, max loss, max end/L',m[0].min(),m[1].min(),m[2].max(),m[3].max(),flush=True)
