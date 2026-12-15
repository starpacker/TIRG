"""Pointwise movement of fast_noise residual, Gaussian static comparison only."""
import diss as di
import numpy as np
from scipy.sparse import csr_matrix
from scipy.linalg import svdvals
q,k,u,mx=di.q,di.k,di.u,di.mx
X=1+.4*k
r=np.sqrt(q)
def coeff(t):
 m=t.shape[1]-1
 K,Y=k[t],q[t]
 f=.01*(K.sum(1)[:, None]-2*K)-0.824/2 if m==2 else np.full_like(Y,-1/6)
 J=Y.sum(1)**2-(Y*Y).sum(1)
 return (-.5*m)*(Y*f).sum(1)/((X[t]*Y).sum(1)+J)
def op(M):
 return svdvals(M,check_finite=False)[0]
dims=123
def setup(maps=None):
 if maps is None:maps=di.fast_noise()
 i,j,l=mx.p3.T
 a=coeff(mx.p3)
 div=np.eye(123)[61]*a[j+l==122].sum()
 ii,jj=np.indices((dims,dims)).reshape(2,-1)
 sub=2*coeff(np.stack((122-ii,jj,122-jj,ii),axis=1)).reshape(dims,dims).sum(1)
 # Sparse grouped operator from 16: contract the last two legs of A
 _,idk=np.unique(k,return_inverse=True)
 ids=di.code(u[ii]+u[jj])*100+10*np.minimum(idk[ii],idk[jj])+np.maximum(idk[ii],idk[jj])
 labels,rep,ids=np.unique(ids,return_index=True,return_inverse=True)
 ip=np.arange(len(labels))
 lo=np.searchsorted(labels,labels//100*100)
 hi=np.searchsorted(labels,labels//100*100+100)
 row=np.repeat(ip,hi-lo)
 col=np.arange(len(row))-np.repeat(np.cumsum(hi-lo)-hi,hi-lo)
 f,g=rep[row],rep[col]
 a4=coeff(np.stack((122-ii[f],122-jj[f],ii[g],jj[g]),axis=1))
 H=csr_matrix((a4.astype(complex),(row,col)),shape=(len(ip),len(ip)))
 out=ids.reshape(dims,dims)[:,::-1].ravel()
 E=csr_matrix((np.ones(dims*dims,complex),out,np.arange(dims*dims+1)),shape=(dims*dims,len(ip)))
 UT=csr_matrix((np.ones(dims*dims,complex),ids,np.arange(dims*dims+1)),shape=(dims*dims,len(ip))).T.tocsr()
 L=csr_matrix((a.astype(complex),(dims*(122-i)+j,l)),shape=(dims*dims,dims))
 def mult(v):return (E@(H@(UT@v.ravel()))).reshape(dims,dims)
 def lin(v):return (L@v).reshape(dims,dims)
 # Flatten first derivative and quadratic coefficients, isolating zero mode.
 i,j,l,m=mx.p4.T
 a=coeff(mx.p4)
 def square(key,val):
  return np.bincount(key,weights=val**2,minlength=13**3)
 key=di.code(u[l]+u[m])
 BN=square(key,a/(r[l]*r[m]))
 BP=square(key,a/(r[i]*r[l]*r[m]))
 key=di.code(u[i]+u[m])
 BR=square(key,a*X[i]/(r[i]*r[j]*r[l]*r[m]))
 BD=square(key,a*(q[j]+q[l]+q[m])/(r[j]*r[l]*r[m]))
 cN2=np.sqrt(BN.max())
 cP2=np.sqrt(BP.max())
 cR3=2*np.sqrt(BR.max())/3
 cD3=np.sqrt(BD.max())/3
 def table(t):
  return np.bincount(i*123+m,weights=t,minlength=123**2).reshape(dims,dims)
 ix=m==61
 tr=np.zeros(len(m))
 tr[ix]=coeff(mx.p4[ix,:3])
 def group(first,second):
  return np.sqrt(table(second**2)),np.array([table(t)[:,61] for t in [first**2,2*first*second,second**2]])
 frames=[group(tr/r[i],2*a/r[i]),
         group(tr/(r[i]*r[j]),2*a/(r[i]*r[j])),
         group(tr*X[i]/(r[i]*r[j]*r[l]),2*a*X[i]/(r[i]*r[j]*r[l])),
         group(tr*(q[j]+q[l])/(2*r[j]*r[l]),a*(q[j]+q[l]+q[m])/(r[j]*r[l]))]
 tab=np.stack([v for v,g in frames])
 zero=np.stack([g for v,g in frames])
 pp=di.code(u[ii]+u[jj])
 def groupnorm(x):
  T=tab*abs(x)
  z=x[61].real
  T[:,:,61]=np.sqrt(zero[:,0]+z*(zero[:,1]+z*zero[:,2]))
  M=T.reshape(4,-1)
  w=np.ones((4,123))
  for _ in range(6):
   y=np.array([np.bincount(pp,weights=s*v[ii],minlength=13**3) for s,v in zip(M,w)])
   g=(T*y[:,pp].reshape(T.shape)).sum(2)
   bound=np.max(g/w,axis=1)
   w=g+1.e-15
  return np.sqrt(bound)
 def calc(z,N,R,debug=False):
  x=z-di.mean
  delta=N@(q*x)-div-sub*x
  diff=lin(q*x)+2*mult(np.outer(x,q*x))
  diff[np.diag_indices(dims)]-=sub
  Nw=N/r[:,None]
  d1=(N*q+diff)/r
  D1=op(d1)
  N1,P1,R2,D2=groupnorm(x)
  # First derivative of R excluding -(DN)*DN
  J=(-2*X[:,None]*N+lin(delta)+2*mult(np.outer(x,delta))-2*mult(N[:,::-1]))/r
  R1=op(J/r[:,None]+Nw@d1)+N1*N1
  NN=np.linalg.norm(N)
  D0=np.linalg.norm(delta)
  P0=op(Nw)
  # R1 term
  vec=np.array([np.linalg.norm(R/r),R1,R2,cR3,0.,0.])
  # Q^-1/2 times M delta
  v2=np.convolve([P0,P1,cP2],[D0,D1,D2,cD3])
  v2[:2]=0.
  vec+=v2
  # g term
  v3=np.convolve([N1,2*cN2],[NN,N1,cN2])
  v3[:2]=0.
  vec[:4]+=v3
  if debug:return vec,np.array([NN,N1,cN2]),J/r[:,None]+Nw@d1
  return vec,np.array([NN,N1,cN2])
 return calc

def check():
 from time import perf_counter
 rng=np.random.default_rng(7218712)
 maps=di.fast_noise()
 calc=setup(maps)
 # Real orthonormal coordinates. Positive momenta by lexicographic order.
 E=np.zeros((123,123),complex)
 E[0,61]=1
 for j in range(61):
  E[1+2*j,[j,122-j]]=1/np.sqrt(2.)
  E[2+2*j,[j,122-j]]=np.array([1j,-1j])/np.sqrt(2.)
 assert np.allclose(E,E[:,::-1].conj()) and np.allclose(E@E.conj().T,np.eye(123))
 z=di.gsample(rng)
 N,R=maps(z)
 t0=perf_counter()
 for _ in range(50):v,n,J=calc(z,N,R,True)
 print('seconds per calc', (perf_counter()-t0)/50)
 # Independently recover DN from the original kernels by polarization.
 U=np.stack([(maps(z+x/r)[0]-maps(z-x/r)[0]).ravel()/2 for x in E])
 A=(E.conj()@J@E.T).real
 B=U.conj()@U.T
 assert abs(B.imag).max()<1e-12
 assert np.linalg.norm(U,2)<=n[1]+1e-11
 err=0.
 # The exact first-order coefficient in physical real basis.
 Delta=A-B.real
 probe=[np.eye(123)[i] for i in (0,1,91)]+[np.linalg.svd(Delta)[2][0]]
 probe.extend(np.cos(j*np.arange(123)) for j in [.325,1.234,2.75])
 xs=np.arange(-3.,4.)
 for d in probe:
  d=d/np.linalg.norm(d)
  y=d@E/r
  vals=[maps(z+s*y) for s in xs]
  W=np.array([a/r for _,a in vals])
  Y=np.polynomial.polynomial.polyfit(xs,W,5)
  err=max(err,float(abs((E.conj()@Y[1])-Delta@d).max()))
  assert np.all(np.linalg.norm(Y,axis=1)<=v+1e-10)
  U2=(vals[4][0]+vals[2][0])/2-N
  assert np.linalg.norm(U2)<=n[2]+1e-10
 assert err<1e-10
 print('direct Taylor first-order maximum discrepancy',err)
 print('witness center',v,n)
if __name__=='__main__':check()
