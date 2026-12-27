"""Conditional high-shell quadratic gate marginal by exact Wick tensors,
one-dimensional characteristic quadrature. Deterministic fixtures only.
"""
import numpy as np
from math import sqrt,pi
from scipy.integrate import quad
from mh_local_affine_check import wave,K,idx,N,n,h,g,field,restrict,model,state,data,logq
from mh_bridge_shape_descriptor import ebasis
from mh_gate_conditional_chaos import chaoscost,fft,coeff,loggate
Q=K+1;lam=82;W=[tuple(k)for k in wave]
S=[k for k,q in zip(W,Q) if q==lam];v=2*h*len(S);sig=sqrt(2*h)
basis=np.array([e for k in S if k>tuple(-a for a in k) for e in ebasis(k)])
d=len(basis);assert d==30
sp=[[(W[i],e[i])for i in np.flatnonzero(e)]for e in basis]
E=np.array([field(e).ravel()for e in basis]).T
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
# A_j tensors in complex Fourier output basis with real Gaussian input.
A3=np.zeros((len(W),d,d,d),complex)
for i in range(d):
 for j in range(d):
  for k in range(d):
   for a,ca in sp[i]:
    for b,cb in sp[j]:
     for c,cc in sp[k]:
      out=idx.get(add(add(a,b),c))
      if out is not None:A3[out,i,j,k]+=sig**3*ca*cb*cc
C3zero=6*np.vdot(A3,A3).real
C3quad=18*np.einsum('pikl,pjkl->ij',A3.conj(),A3,optimize=True).real
def polynomial(x,mu):
 X=field(x);M=field(mu);QM=field(Q*mu)
 G=model(x)[1]
 # Wick projection of local terms; quadratic matrix is coefficient of :xi_i xi_j:.
 c0=(M**4-2*X*M**3+2*X**3*M-X**4)/24-h*QM*M**3/12
 c1=(4*M**3-6*X*M*M+2*X**3)/24-h*(3*QM*M*M+lam*M**3)/12
 c2=(6*M*M-6*X*M)/24-h*(3*QM*M+3*lam*M*M)/12
 c3=(4*M-2*X)/24-h*(QM+3*lam*M)/12
 c4=1/24-h*lam/12
 ell0=np.mean(c0+v*c2+3*v*v*c4)+h/4*(np.vdot(G,G).real-np.vdot(Q*mu,Q*mu).real-2*h*d*lam**2)
 ell1=sig*E.T@(c1+3*v*c3).ravel()/N-h/2*sig*lam*np.real(basis.conj()@(Q*mu))
 ell2=sig**2*(E.T@((c2+6*v*c4).ravel()[:,None]*E))/N-h/4*sig**2*lam**2*np.eye(d)
 A0=restrict(M**3+3*v*M)
 F=fft(M*M+v)
 A1=np.zeros((len(W),d),complex)
 for i in range(d):
  for l,cl in sp[i]:
   A1[:,i]+=3*sig*cl*np.array([coeff(F,sub(k,l)) for k in W])
 A2=np.zeros((len(W),d,d),complex)
 for i in range(d):
  for j in range(d):
   for l,cl in sp[i]:
    for m,cm in sp[j]:
     A2[:,i,j]+=3*sig**2*cl*cm*np.array([mu[idx[z]] if (z:=sub(sub(k,l),m))in idx else 0 for k in W])
 # Product Wick expansion of ||A0+A1+A2+A3||² through degree 2:
 n0=np.vdot(A0,A0).real+np.vdot(A1,A1).real+2*np.vdot(A2,A2).real+C3zero
 n1=(2*np.einsum('p,pi->i',A0.conj(),A1)+4*np.einsum('pj,pij->i',A1.conj(),A2)+12*np.einsum('pjk,pijk->i',A2.conj(),A3,optimize=True)).real
 n2=(2*np.einsum('p,pij->ij',A0.conj(),A2)+np.einsum('pi,pj->ij',A1.conj(),A1)+6*np.einsum('pk,pijk->ij',A1.conj(),A3,optimize=True)+4*np.einsum('pik,pjk->ij',A2.conj(),A2,optimize=True)).real+C3quad
 return ell0-h*n0/144,ell1-h*n1/144,(ell2-h*n2/144)
def marginal(m,b,A):
 eig,U=np.linalg.eigh(A);b=U.T@b;c=m-np.trace(A)
 assert max(eig)<0
 def mgf(s):
  z=1-2*s*eig
  return np.exp(s*c-.5*np.log(z).sum()+.5*s*s*np.sum(b*b/z))
 tmax=4000.
 M1=mgf(1.).real
 def integrand(t):return (mgf(1j*t)-mgf(1+1j*t)).imag/t
 # Split oscillatory integral; independent refinement.
 vals=[]
 for stride in [100.,50.]:
  pts=np.arange(0,tmax+stride,stride)
  I=sum(quad(integrand,l,r,epsabs=1e-11,epsrel=1e-10,limit=150)[0] for l,r in zip(pts[:-1],pts[1:]))
  vals.append((1-M1)/2-I/pi)
 assert abs(vals[0]-vals[1])<1e-8
 k=min(abs(eig));kt=min(abs(eig/(1-2*eig)))
 tail=((2*k*tmax)**(-d/2)+M1*(2*kt*tmax)**(-d/2))/(pi*d/2)
 return vals[1],tail,min(eig),max(eig),M1
if __name__=='__main__':
 for scale in (.8,4.,8.):
    x=state(scale,.3);_,mu=data(x,True)
    z=state(.3,.6);z[Q==lam]=0;mu+=z
    m,b,A=polynomial(x,mu)
    assert np.max(abs(A-A.T))<1e-12
    cost=chaoscost(x,mu);k=cost['kappa']
    r2,tail,emin,emax,M1=marginal(m,b,A)
    assert emax<=-h*k+1e-12,(emax,k)
    s=cost['remainderL2'];lo=max(0.,r2-s);hi=min(1.,r2+s)
    # Because actual r and surrogate r2 are scalar marginal probabilities,
    # sqrt difference is bounded by their squared error divided by r2.
    err=s*s/r2
    # Compare exact gate and exact Wick projection at deterministic high coordinates.
    print('fixture',scale,'mean',m,'quadratic eigen range',emin,emax,'r2',r2,'analytic truncation tail',tail,'r actual interval diagnostic',lo,hi,'reject scalar Hellinger² price',err,'Mg1',M1)
 # Holding block comparison when the rejected candidate's low modes are fixed
 # in H and actual high modes are integrated out. Keep q_low separately.
 x=state(4.,.3);_,mu=data(x,True)
 z=state(.3,.6);z[Q==lam]=0;mu+=z
 m,b,A=polynomial(x,mu); r2,*_=marginal(m,b,A);s=chaoscost(x,mu)['remainderL2']
 for k in [(1,2,0),(2,1,0),(0,0,0)]:
   es=ebasis(k) if k!=(0,0,0) else [np.eye(1,len(x),idx[k],dtype=complex).ravel()]
   for amp in (.01,.05,.1):
     xp=x+amp*es[0]
     _,mp=data(xp,True);mp[Q!=lam]=mu[Q!=lam]
     m1,b1,A1=polynomial(xp,mp);r21,*_=marginal(m1,b1,A1);s1=chaoscost(xp,mp)['remainderL2']
     dL=sqrt((m-m1)**2+np.sum((b-b1)**2)+2*np.sum((A-A1)**2))
     assert abs(r2-r21)<=dL+1e-9
     lo=min(r2-s,r21-s1)
     # Triangle gives actual rejection probability difference bound from
     # shared Gaussian high innovation and both residual norms.
     diff=min(dL,abs(r2-r21))+s+s1
     logosc=diff/lo if lo>0 else np.inf
     print('holding-pair',k,amp,'surrogate r delta',r21-r2,'quadratic coupling L2',dL,'two residual sigma',s+s1,'log-factor oscillation price',logosc)

 # Independent exact-degree quadrature check on two high directions:
 # degree-six gate times degree-two Hermite test => five nodes suffice.
 from numpy.polynomial.hermite_e import hermegauss
 lines,wts=hermegauss(5);wts=wts/np.sqrt(2*np.pi)
 basis=basis[:2];d=2;v=2*h*d;sp=sp[:2];E=E[:,:2]
 A3=A3[:,:2,:2,:2]
 C3zero=6*np.vdot(A3,A3).real
 C3quad=18*np.einsum('pikl,pjkl->ij',A3.conj(),A3,optimize=True).real
 m,b,A=polynomial(x,mu)
 def logpoly(y):
    _,G0,_=model(x);_,Gy,_=model(y)
    X=field(x);Y=field(y)
    return np.mean((X+Y)*(Y-X)**3)/24+h/4*(np.vdot(G0,G0).real-np.vdot(Gy,Gy).real)
 mQ=0.;bQ=np.zeros(d);AQ=np.zeros((d,d))
 for i,l in enumerate(lines):
    for j,r in enumerate(lines):
       z=np.array([l,r]);w=wts[i]*wts[j];gate=logpoly(mu+sig*(z@basis))
       mQ+=w*gate;bQ+=w*gate*z;AQ+=.5*w*gate*(np.outer(z,z)-np.eye(d))
 err=max(abs(m-mQ),np.max(abs(b-bQ)),np.max(abs(A-AQ)))
 assert err<2e-12,err
 print('two-high-direction exact-degree independent Gauss-Hermite Wick coefficients PASS',err)
