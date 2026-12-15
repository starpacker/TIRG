"""Direct finite-dimensional mixed generator, no derivative cancellation used."""
from envelope import *
def verify():
 rng=np.random.default_rng(760066)
 compare=noise(1+.4*k)
 err=0.
 for K in [L[3],L[4]]:
  value,der,contract,rate=cubic(K)
  z=gsample(rng)
  N,R=compare(z)
  a=case(z,N,R,K)
  G=der(z)/rate
  f=G@z/2
  A=N@N+2*N
  B=force(z)-R
  # Independent checks using the real conjugate Fourier basis
  eye=np.eye(n)
  basis=np.stack([pack(e) for e in eye],axis=1)
  basis/=np.linalg.norm(basis,axis=0)
  np.testing.assert_allclose(basis.conj().T@basis,eye,atol=2e-14)
  dsum=sum((der(t)@(A@t)) for t in basis.T)
  np.testing.assert_allclose(dsum,contract(A),atol=1e-12)
  h=1e-5
  for j in (0,19,61,74):
   t=basis[:,j]
   np.testing.assert_allclose((force(z+h*t)-force(z-h*t))/(2*h),jac(z)@t,atol=1e-9)
  for lam in (.00165,.006):
   base,fun=objective(z,N,R,a,lam)
   alpha=1.
   aa=blocks(z,N,R,a,K,lam,alpha)
   price=bound(aa,R,alpha)[3]
   for s in (0.,.001,.1,1,2,10):
    w=(gsample(rng)-mean)*s
    T0=value(z)+dot(f,R)-2*dot(G,N+N@N)
    dw=force(z+w)-B
    exact=value(z+w)+dot(f+lam*w,dw)+dot(w,G@B+dsum/rate)-2*dot(G,N+N@N)-T0
    alt=-lam*fun(vec(w*np.sqrt(q)))[0]
    delta=abs(exact-alt)/(1+abs(alt))
    err=max(err,delta)
    assert delta<1e-11
    u=dot(w,w)
    full=exact/lam+alpha*(u*(dot(w,dw)+dot(N,N))+2*dot(N@w,N@w))
    assert np.isfinite(price) and full<=price+1e-10
    assert abs(value(w))<=np.sqrt(u)*dot(w,aa[-1]*w)*lam+1e-11
  y=np.isin(k,K)*1.
  if K==L[4]:y[k==9]=2.
  assert abs(value(y))<=np.sqrt(dot(y,y))*dot(y,aa[-1]*y)*lam+1e-11
 print('direct generator errors',err)
if __name__=='__main__':verify()
