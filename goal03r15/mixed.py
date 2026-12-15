"""Pointwise mixed-cost diagnostic. Gaussian integration only."""
from probe import *
from pathlib import Path
import sys
from scipy.sparse import csr_matrix
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'goal03r14'))
import matrix as mx
from scipy.optimize import minimize
k=mx.bare
q=mx.q
u=mx.xyz
n=len(u)
mean=np.eye(n)[61]*float(b)
def code(p):return (p%13)@np.array([169,13,1])
loc=code(u)
D=code(u[:,None]-u[None,:])
Kdiff=9*((u[:,None]-u[None,:])**2).sum(2)
grad=.01*(k[None,:]+Kdiff-k[:,None])*2
def extend(z):
 h=np.zeros(13**3,complex)
 h[loc]=z
 return h
def physical(z):
 return np.fft.ifftn(extend(z).reshape(13,13,13),norm='forward').real
def spec(x):return np.fft.fftn(x,norm='forward').ravel()
def force(x):
 z=physical(x)
 h=spec(z*z)
 return -(1+k)*x-spec(z**3)[loc]/6+.01*(2*spec(z*physical(k*x))[loc]-k*h[loc])
def jac(x):
 return -np.diag(1+k)-.5*spec(physical(x)**2)[D]+grad*extend(x)[D]
def mult(x):return extend(x)[D]
def vec(x):
 return np.r_[x[:62].real,x[:61].imag]
def pack(x):return np.r_[x[:61]+1j*x[62:],x[61],x[:61][::-1]-1j*x[62:][::-1]]
def realgrad(x):return vec(x)*np.where(np.arange(123)==61,1.,2.)
def gsample(rng):
 z=rng.standard_normal(123)
 z[61]*=np.sqrt(2.)
 return pack(z)/np.sqrt(2*q)+mean
def dot(a,b):return np.vdot(a,b).real
def noise(X):
 # N symmetric matrix and R after removing the solenoidal part of R+2delta N.
 l0=-float(mx.e1)/(2*(X+q))
 out=[]
 for m,t in enumerate([mx.p3,mx.p4],2):
  K=k[t];Y=q[t]
  R=.01*(K.sum(1)[:,None]-2*K)-float(b)/2 if m==2 else np.full_like(Y,-1/6)
  J=Y.sum(1)**2-(Y*Y).sum(1)
  F=(Y*R).sum(1)/((X[t]*Y).sum(1)+J)
  H=-m*F/2
  i,j,p=t[:,:3].T
  col=p if m==2 else n*p+t[:,3]
  out.append(csr_matrix((H,(n*(122-i)+j,col)),shape=(n*n,n**(m-1))))
 A,B=out
 sub=np.zeros((n,n))
 div0=np.zeros(n)
 sd=np.zeros((n,n));d0=np.zeros(n)
 for t,M in zip([mx.p3,mx.p4],out):
  i,j,p=t[:,:3].T
  a=p if t.shape[1]==3 else n*p+t[:,3]
  vals=np.array(M[n*(122-i)+j,a]).ravel()
  mask=p+j==122
  if t.shape[1]==3:
   np.add.at(div0,122-i[mask],vals[mask])
   np.add.at(d0,122-i[mask],vals[mask]/q[j[mask]])
  else:
   l=t[:,3]
   np.add.at(sub,(122-i[mask],l[mask]),2*vals[mask])
   np.add.at(sd,(122-i[mask],l[mask]),2*vals[mask]/q[j[mask]])
 wick=np.diag(1/q)[:,::-1].ravel()
 def evaluate(x):
  z=x-mean
  lin=A@z
  quad=B@(np.outer(z,z).ravel()-wick)
  N=np.diag(l0)+(lin+quad).reshape(n,n)
  delta=N@(q*z)-div0-sub@z
  g=(A.T@N.conj().ravel())[::-1]+2*((B.T@N.conj().ravel()).reshape(n,n)@z)[::-1]
  # Symmetric kernel identity for projected residual at orders two and three:
  # form N's separate divergences and rescale the output.
  r0=np.eye(n)[61]*float(mx.e0)
  r1=-2*X*l0*z
  r2=-X*(lin.reshape(n,n)@z-d0)
  r3=-2*X/3*(quad.reshape(n,n)@z-sd@z)
  return N,r0+r1+r2+r3+N@delta-g
 return evaluate
def cubic(K):
 v,a,T=geometry(K)
 labels=np.array([list(map(tuple,u)).index(tuple(i)) for i in v])
 i,j,l=labels[np.concatenate([T[:,p] for p in permutations(range(3))])].T
 size=len(i)
 rate=sum(K)+3*float(r)
 def value(z):return (z[i]*z[j]*z[l]).real.mean()
 def der(z):
  o=np.zeros((n,n),complex)
  np.add.at(o,(122-i,j),6*z[l]/size)
  return o
 def contract(M):
  o=np.zeros(n,complex)
  np.add.at(o,122-i,6*M[j,122-l]/size)
  return o
 return value,der,contract,rate
def case(z,N,R,K):
 value,der,contract,rate=cubic(K)
 B=force(z)
 J=jac(z)
 G=der(z)/rate
 f=G@z/2
 NN=N@N
 A=NN+2*N
 a0=dot(f,B+q*(z-mean))-dot(G,NN)
 lin=G@(B+q*(z-mean)-R)+contract(A)/rate+(J+np.diag(q)).conj().T@f
 # f . (.02 |grad w|^2 - .5 z w^2)
 S=der(z)/2-.5*spec(physical(f)*physical(z))[D]+.01*(k[:,None]+k[None,:]-Kdiff)*extend(f)[D]
 return a0,lin,S,f,value,der
def objective(z,N,R,arm,lam,check=False):
 a0,lin,S,f,value,der=arm
 base=a0+lam*dot(N,N)
 linear=lin+lam*R
 M=S-lam*(np.diag(k+1)+.5*spec(physical(z)**2)[D]-.02*mult(k*z))
 zz=physical(.5*lam*z+f/6)
 def fun(t):
  w=pack(t)/np.sqrt(q)
  y=physical(w)
  v=spec(y*y)[loc]
  Kw=physical(k*w)
  m=M@w
  L=dot(w,linear+m)+value(w)+.01*lam*dot(k*w,v)-np.mean(y**3*(zz+lam*y/6))
  grad=linear+2*m+der(w)@w/2+.01*lam*(k*v+2*spec(y*Kw)[loc])-spec(y*y*(3*zz+2*lam*y/3))[loc]
  return -L/lam,-realgrad(grad/np.sqrt(q))/lam
 if check:
  t=np.sin(np.arange(n))
  h=.5e-5
  a=np.cos(np.arange(n))
  assert abs((fun(t+a*h)[0]-fun(t-a*h)[0])/(2*h)-fun(t)[1]@a)<1e-6
 return base,fun
