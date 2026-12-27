"""Deterministic Gaussian diagnostic of the frozen T4 static B-triad sign signal.
Not a true Gibbs mean certificate; protected T4 residual and required precision
estimated without new random acquisitions.
"""
from itertools import product
import numpy as np
from math import sqrt,exp
W=[k for k in product(range(-3,4),repeat=3)if sum(a*a for a in k)<=9]
ix={k:i for i,k in enumerate(W)};n=len(W);zero=ix[(0,0,0)]
K=np.array([9*sum(a*a for a in k)for k in W]);q=K+2.67010586735269;h=.001;lam=.94;eta=.83
neg=lambda k:tuple(-a for a in k)
minus=lambda k,l:tuple(-a-b for a,b in zip(k,l))
I=[];J=[];L=[]
for i,k in enumerate(W):
 for j,l in enumerate(W):
  m=ix.get(minus(k,l))
  if m is not None:I.append(i);J.append(j);L.append(m)
I,J,L=map(np.array,(I,J,L));idx={(int(i),int(j)):k for k,(i,j)in enumerate(zip(I,J))}
f=.01*(K[I]+K[J]-K[L]);a=np.sqrt(1-.002*q)
c=sum(.02*K/q)
def sym(z):return np.array([(z[k]+z[idx[j,l]]+z[idx[l,i]])/3 for k,(i,j,l) in enumerate(zip(I,J,L))])
src=sym(f*q[L]*a[I]*a[J]);dec=1-lam+lam*a[I]*a[J]*a[L]
A=0.;T=np.zeros(len(I));records={}
for step in range(1,65):
 v=f-3*T;m=np.bincount(J,weights=v/q[I],minlength=n)
 Anew=(1-lam+lam*a[zero])*A+lam*h*(q[zero]*c+eta*sum(m/q))
 Tnew=dec*T+lam*h*(src+eta*((c-A)/6+(m[I]+m[J]+m[L])/3))
 A,T=Anew,Tnew
 if step in (48,52,56,60,64):records[step]=(A,T.copy())
def moments(A,T,k):
 i,j,l=map(ix.__getitem__,k);z=A*A/q[zero]+6*np.sum(T*T/(q[I]*q[J]*q[L]))
 t=T[idx[i,j]];assert np.max(abs(T[(I==i)&(J==j)]-t))<1e-10
 # Gaussian derivative identity for E[x_i*x_j*x_l*u^3], reverse
 # momenta equivalent by parity of T. u_i are centered quadratic chaoses.
 M=0.
 for p,wp in enumerate(W):
  r=ix.get(minus(W[i],wp))
  s=ix.get(minus(W[j],neg(wp)))
  if r is None or s is None:continue
  if (ix[neg(W[r])],ix[neg(W[s])]) not in idx:continue
  M+=8*(3*T[idx[i,p]])*(3*T[idx[j,ix[neg(wp)]]])*(3*T[idx[l,ix[neg(W[r])]]])/(q[p]*q[r]*q[s])
 def linear_u_quad(k):
  # E[u x_k u_k]: Wick cube plus linear zero from a contraction.
  uu=0.
  for p,wp in enumerate(W):
   r=ix.get(minus(W[k],wp))
   if r is not None:uu+=18*T[idx[k,p]]**2/(q[k]*q[p]*q[r])
  uu+=6*A*T[idx[k,ix[neg(W[k])]]]/(q[zero]*q[k])
  return uu
 Eder3=6*M+6*6*t*(linear_u_quad(i)+linear_u_quad(j)+linear_u_quad(l))+18*z*t
 uF=6*t/(q[i]*q[j]*q[l]);u3F=Eder3/(q[i]*q[j]*q[l])
 wOdd=(1-z/2)*uF+u3F/6
 return z,t,uF,u3F,wOdd
if __name__=='__main__':
 # Count each unordered trio up to global negation with B shell 9,18,45.
 k=((-1,0,0),(-1,-1,0),(2,1,0))
 tri=[]
 for i,j,l in zip(I,J,L):
  if sorted([K[i],K[j],K[l]])==[9,18,45]:
   p=tuple(sorted([W[i],W[j],W[l]]));pn=tuple(sorted(neg(x)for x in p))
   tri.append(min(p,pn))
 tri=set(tri);print('triangles',len(tri))
 assert len(tri)==24 or len(tri)==12
 qi=[q[ix[i]]for i in k]
 nr=sqrt(.5/np.prod(qi));gr=sqrt(.5/np.prod([K[ix[i]]+1.6 for i in k]))
 # physical Gibbs upper using old density ratio bound; reference variance
 # of orbit average is nr²/m, exact since distinct triangles are Wick orthogonal.
 envelope=exp(.54)/.62632568
 print('bare q* triad RMS',nr,'Gaussian orbit RMS',nr/sqrt(len(tri)),'true Gibbs orbit RMS upper',sqrt(envelope)*gr/sqrt(len(tri)))
 for step,(A,T)in records.items():
  z,t,uF,u3F,val=moments(A,T,k)
  print('time',step,'A',A,'z',z,'B triad coeff',t,'Gauss trial uF,u³F,wOddF',uF,u3F,val,'required target L2 Gaussian scale',abs(val)/(sqrt(envelope)*gr/sqrt(len(tri))))
