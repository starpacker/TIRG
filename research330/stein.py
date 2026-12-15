from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research322/reverse.py').read_text().split('def replay')[0])
from parity_reference import fft,ifft
K=np.stack(np.meshgrid(*([np.fft.fftfreq(14)*42]*2+[np.fft.rfftfreq(14)*42]),indexing='ij'))
mask=Q<=82
n=mask*(1+(np.indices(Q.shape)[2]>0))
assert n.sum()==123
hidden=mask&~obs
R=1-d*(Q+1.67)
S=.002/(1-R*R)
def B(x,y):
 return fft(np.sum(ifft(1j*K*x[:,None])*ifft(1j*K*y[:,None]),1))
def BT(x,m):
 return -(1j*K*fft(ifft(1j*K*x[:,None])*ifft(m)[:,None])).sum(1)
def chain(dat,i):
 states,W,V,E=dat
 X=np.array(states)[:-1,i]
 e=np.array([a[i] for a,b in E])
 Y=X+d*mix_front(X)[0]+e
 mv=np.any(np.array(states)[1:,i]!=X,axis=(1,2,3))
 z=np.concatenate((X[:1],Y))
 j=np.arange(1,N+1)
 k=np.maximum.accumulate(np.r_[0,mv[:-1]*np.arange(1,N)])
 assert np.max(abs(z[k]-X))<1e-13
 target=(W[:64,i].prod(0).mean()-V[48:,i].prod(0).mean())/2
 return z,k,j,mv,target
def cov(G,k):
 a=G.copy()*hidden
 for i in range(N,0,-1):a[k[i-1]]+=R*a[i]
 a[0]*=S
 for i in range(1,N+1):a[i]=.002*a[i]+R*a[k[i-1]]
 return a
def model(z,k,j,mv,rev):
 sel=j>48 if rev else j<=64
 x,y=(np.where(mv,j,k),np.where(mv,k,j)) if rev else (k,j)
 x,y=x[sel],y[sel]
 X=z[x];e=z[y]-R*X
 H=X*hidden;V=X*obs
 F0=B(V,V);F1=2*B(V,H);F2=B(H,H)
 assert abs(dot(F0,e*obs)).max()<1e-12
 L=.01*dot(F0+F1+F2,e).sum()
 G=np.zeros_like(z)
 U=.01*(F0+F1/2+F2/3)*hidden
 U[:,0,0,0]+=.01*2/3*np.sum(n*hidden*(Q-1)*S)
 D=.02*(BT(V,e*(obs+hidden/2))+BT(H,e*(obs/2+hidden/3)))*hidden
 np.add.at(G,x,D-R*U)
 np.add.at(G,y,U)
 w=cov(G,k)
 grad=.01*(dot(F0+F1+F2,w[y]-R*w[x])+2*dot(BT(X,e),w[x])).sum()
 return L,w,grad
def gate_deriv(z,k,j,mv):
 x,y=z[k],z[j]
 f,F,H=mix_front(x)
 g,_,J=mix_front(y)
 e=y-x-d*f
 b=x-y-d*g
 A=H-J+(dot(e,e)-dot(b,b))/(4*d)
 assert np.all(A[~mv]<0)
 def hess(x,v):return Q*v+fft(ifft(x)**2*ifft(v)/2)
 def deriv(w):
  u,v=w[k],w[j]
  E=dot(e,v-u+d*hess(x,u))/(2*d)
  B=dot(b,u-v+d*hess(y,v))/(2*d)
  r=-np.expm1(A[~mv])
  da=-dot(f,u)+dot(g,v)+E-B
  ang=-dot(f[:1],u[:1])[0]+E.sum()-da[mv&(A<0)].sum()
  ref=dot(z[:1]/S,w[:1])[0]+dot(y-R*x,v-R*u).sum()/.002
  return ref-ang,da[~mv]*np.exp(A[~mv])/r,r
 return deriv
def compute(dat):
 z,k,j,mv,target=dat
 func=gate_deriv(z,k,j,mv)
 out=[]
 for rev in (0,1):
  l,w,a=model(z,k,j,mv,rev)
  c,b,r=func(w)
  out.append([l,a,c,*[np.prod(r/(r+eps))*(a+l*(-l+c-((1+eps/(r+eps))*b).sum()))/4 for eps in [1e-5,.001,.01]]])
 return target,np.array(out)
if __name__=='__main__':
 data=[]
 for path in paths:
  dat=collect(path)
  for i in range(4):data.append(compute(chain(dat,i)))
 A,C=map(np.array,zip(*data))
 np.savez(root/'research330/data.npz',target=A,rows=C)
 result=A[:,None]+C[:,0,3:]-C[:,1,3:]
 print(result)
 print(np.mean(result**2,0)**.5)
