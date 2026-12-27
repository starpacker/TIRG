"""Exact field-sign/translation orbit pairing, no physical samples.
Deterministic R3 likelihood and finite Gaussian mixture algebra diagnostics.
"""
import numpy as np
from scipy.special import logsumexp
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.hermite_e import hermegauss
from mh_local_affine_check import model,state,idx,wave,h,logq,data
from mh_bridge_resolvent_price import nu
F=nu.numerator/nu.denominator
def K(u):return 2*u*np.arctanh(u)
def jensen(a,b,c):
 return ((1+b)*K((a+c)/(1+b))+(1-b)*K((a-c)/(1-b)))/2-K(a)
def sign_path(X,nactive=66):
 # Accepted extended-path densities relative to reversible passive reference.
 m=[];v=[];mr=[];vr=[]
 for x,y in zip(X[:-1],X[1:]):
  _,G,f=model(x);_,H,g=model(y)
  m.append(.5*np.vdot(f,y-x+h*G).real);v.append(h/2*np.vdot(f,f).real)
  mr.append(.5*np.vdot(g,x-y+h*H).real);vr.append(h/2*np.vdot(g,g).real)
 mf=sum(m[:nactive]);vf=sum(v[:nactive]);mb=sum(mr[-nactive:]);vb=sum(vr[-nactive:])
 L=np.array([[mf-vf/2,-mf-vf/2],[mb-vb/2,-mb-vb/2]])
 w=np.exp(L-logsumexp(L))
 a=w[0].sum()-w[1].sum();b=w[:,0].sum()-w[:,1].sum();c=w[0,0]+w[1,1]-w[0,1]-w[1,0]
 return L,a,b,c
def orbit_beta(q):
 # q=norm(C), clean vectors +C and -C; scalar orientation posterior lambda=tanh(q(q+N)).
 nodes,w=hermegauss(100);w/=np.sqrt(2*np.pi)
 return np.sum(w*np.tanh(q*(q+nodes))**2),1-np.exp(-q*q/2)/np.sqrt(1+q*q)
def test_path():
 # deterministic field history, no sampled flags or measurements.
 for amp in (.8,2.,4.):
  X=np.array([state(amp*(1+.08*np.sin(i/9)),.3+.02*i)for i in range(113)])
  phase=-((-1.)**wave[:,0]);Y=X*phase
  L,a,b,c=sign_path(X);P,d,e,f=sign_path(Y)
  assert np.max(abs(L[:,::-1]-P))<1e-10 and abs(a-d)+abs(b+e)+abs(c+f)<1e-10
  for k in [(1,0,0),(-1,-1,0),(1,2,0)]:
   assert np.max(abs(X[:,idx[k]]-Y[:,idx[k]]))<1e-12
  assert np.max(abs(X[:,idx[(2,1,0)]]+Y[:,idx[(2,1,0)]]))<1e-12
  # Conditional orbit C tested with frozen variance convention.
  q=np.sqrt(2*np.sum(abs(X[[48,52,56,60,64],idx[(2,1,0)]])**2)/F)
  eg,upper=orbit_beta(q);assert eg<=upper+1e-10
  t,w=leggauss(120);bt=(b+t*c)/(1+t*a);kt=(c-a*b)/(1+t*a)**2
  gap=np.sum(w*(1+t*a)*kt**2/(1-bt**2))
  assert abs(gap-jensen(a,b,c))<1e-10
  print('actual R3 deterministic orbit',amp,'a,b,c',a,b,c,'q_B',q,'orientation explained',eg,'upper',upper,'K gap',gap,'price',upper*gap)
def mixture():
 # two sign-paired hidden orbits, one fixed common history Z.
 a=np.array([.25,-.25]);b=np.array([.4,.2]);c=np.array([.15,-.3]);q=np.array([.4,1.2]);rho=np.array([.5,.5])
 for ai,bi,ci in zip(a,b,c):
  assert min(1+T*ai+S*bi+T*S*ci for T in (-1,1) for S in (-1,1))>0
 nodes,w=leggauss(360);y=9*nodes;w=9*w
 G=lambda x: np.exp(-x*x/2)/np.sqrt(2*np.pi)
 gp=G(y[None,:]-q[:,None]);gm=G(y[None,:]+q[:,None])
 Kmix=(gp+gm)/2;lam=(gp-gm)/(gp+gm)
 jv=[];jloc=[];jhl=[]
 for t in leggauss(70)[0]:
  rp=rho*(1+t*a);M=(rp[:,None]*Kmix).sum(0);poster=(rp[:,None]*Kmix)/M
  at=a/(1+t*a);bt=(b+t*c)/(1+t*a);kt=(c-a*b)/(1+t*a)**2
  A=poster.T@at
  B=np.sum(poster*bt[:,None]*lam,axis=0)
  O=np.sum(poster*(kt+at*bt)[:,None]*lam,axis=0)
  Dmix=(M*A*A)@w
  Dplus=(M*(A+O)**2/(1+B))@w
  J=(M*(O-A*B)**2/(1-B*B))@w
  local=(M*(np.sum(poster*kt[:,None]*lam,axis=0))**2/(1-B*B))@w
  second=(M*(np.sum(poster*(at[:,None]-A)*bt[:,None]*lam,axis=0))**2/(1-B*B))@w
  local_bound=np.sum(rp*np.array([(Kmix[i]*kt[i]**2*lam[i]**2/(1-bt[i]**2*lam[i]**2))@w for i in range(2)]))
  assert abs(Dplus-Dmix-J)<2e-12
  assert local<=local_bound+1e-12 and np.sqrt(J)<=np.sqrt(local)+np.sqrt(second)+1e-10
  jv.append(J);jloc.append(local_bound);jhl.append(second)
 wt=leggauss(70)[1]
 bound=sum(rho[i]*orbit_beta(q[i])[1]*jensen(a[i],b[i],c[i])for i in range(2))
 jL=wt@jloc;jH=wt@jhl;j=wt@jv
 assert jL<=bound+1e-9 and np.sqrt(j)<=np.sqrt(jL)+np.sqrt(jH)+1e-10
 print('finite global mixture: J_t integral',j,'single-path orbit bound',bound,'exact local conditional',jL,'inter-orbit projection second',jH,'combined sqrt bound',(np.sqrt(jL)+np.sqrt(jH))**2)
if __name__=='__main__':test_path();mixture()
