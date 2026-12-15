from stein import *
def check(data,rev):
 z,k,j,mv,_=data
 l,w,g=model(z,k,j,mv,rev)
 c,b,r=gate_deriv(z,k,j,mv)(w)
 assert np.max(abs(w[:,obs]))==0
 def value(z):
  x,y=z[k],z[j]
  f,_,H=mix_front(x)
  h,_,J=mix_front(y)
  a=dot(y-x-d*f,y-x-d*f)/.004
  m=dot(x-y-d*h,x-y-d*h)/.004
  A=H-J+a-m
  s=-np.expm1(A[~mv])
  delta=dot(z[:1]/S,z[:1])[0]/2+dot(y-R*x,y-R*x).sum()/.004
  return delta-H[0]-a.sum()+np.minimum(A[mv],0).sum()+np.log(s*s/(s+.001)).sum()
 h=.0001
 fd=(value(z+h*w)-value(z-h*w))/(2*h)
 assert abs(fd-c+((1+.001/(r+.001))*b).sum())<1e-6
 da=(model(z+h*w,k,j,mv,rev)[0]-model(z-h*w,k,j,mv,rev)[0])/(2*h)
 assert abs(da-g)<1e-8
 # independent evaluation of Gaussian divergence
 u,v=(np.where(mv,j,k),np.where(mv,k,j)) if rev else (k,j)
 sel=j>48 if rev else j<=64
 x,y=z[u[sel]],z[v[sel]]
 trace=.01*np.sum(n*hidden*(Q-1)*S)*(y-R*x)[:,0,0,0].real.sum()
 raw=dot(w[:1],z[:1]/S)[0]+dot(w[j]-R*w[k],z[j]-R*z[k]).sum()/.002
 # trace(C Hess(L3/3)) = 2/3 Wick contraction
 assert abs(raw-l-2*trace/3)<1e-10
 print(rev,abs(fd-c+((1+.001/(r+.001))*b).sum()),abs(da-g),raw-l-2*trace/3)
for path in paths:
 dat=collect(path)
 for rev in [0,1]:check(chain(dat,0),rev)
