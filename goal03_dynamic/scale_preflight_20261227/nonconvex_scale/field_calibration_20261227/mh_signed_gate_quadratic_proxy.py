"""Exact conditional mean/linear/quadratic Hermite coefficients of true gate
on a conjugacy-closed highest-shell Gaussian. Deterministic quadrature only.
"""
import numpy as np
from itertools import product
from collections import Counter
from numpy.polynomial.hermite_e import hermegauss
n=25;N=n**3;h=.001;a=2*h
W=[k for k in product(range(-3,4),repeat=3)if sum(j*j for j in k)<=9];ix={k:i for i,k in enumerate(W)};Q=np.array([1+9*sum(j*j for j in k)for k in W])
cells=tuple(np.array(W)[:,i]%n for i in range(3))
def neg(k):return tuple(-i for i in k)
def add(k,l):return tuple(i+j for i,j in zip(k,l))
def grid(x):
 p=np.zeros((n,n,n),complex);p[cells]=x
 return (np.fft.ifftn(p)*N).real
def proj(x):return (np.fft.fftn(x)/N)[cells]
def conv(x,c):return np.fft.ifftn(np.fft.fftn(x)*c).real
def fcoeff(dic):
 A=np.zeros((n,n,n),float)
 for k,m in dic.items():A[tuple(i%n for i in k)]=m
 return A
def basis(S):
 E=[]
 for k in S:
    if k<=neg(k):continue
    for v in (1,1j):
      e=np.zeros(len(W),complex);e[ix[k]]=v/np.sqrt(2);e[ix[neg(k)]]=np.conj(v)/np.sqrt(2);E.append(e)
 return np.array(E)
def gate(x,y):
 X,Y=grid(x),grid(y);Gx=Q*x+proj(X**3)/6;Gy=Q*y+proj(Y**3)/6
 return h/4*(np.vdot(Gx,Gx).real-np.vdot(Gy,Gy).real)+np.mean((X+Y)*(Y-X)**3)/24
class Shell:
 def __init__(self,S):
    self.S=S;self.E=basis(S);self.Ef=np.array([grid(e)for e in self.E])
    self.var=a*len(S)
    C2=Counter(add(i,j)for i in S for j in S);C3=Counter(add(i,j)for i in S for j in C2 for _ in ()) # replaced below
    C3=Counter()
    for k,m in C2.items():
      for j in S:C3[add(k,j)]+=m
    self.conv1=fcoeff(Counter(add(i,j)for i in W for j in S))*a
    D=Counter()
    for k,m in C2.items():
      for l in W:D[add(k,l)]+=m
    self.conv2=fcoeff(D)*a*a
    self.C2=C2;self.C3=C3
    self.c2vec=np.array([sum(C2[add(k,neg(l))]for k in W)for l in W])
    self.c3sum=sum(C3[k]for k in W)
 def coeff(self,x,mu):
    X,M=grid(x),grid(mu);v=self.var;Qmu=grid(Q*mu);M2=M*M+v
    EN=proj(M**3+3*v*M)/6;ENf=grid(EN);Gbar=Q*mu+EN
    # G(Y) exact Wick degrees 0,1,2,3.
    B=np.array([Q*e+proj(M2*ef)/2 for e,ef in zip(self.E,self.Ef)])
    EGsq=np.vdot(Gbar,Gbar).real+a*np.vdot(B,B).real+a*a/2*np.sum(self.c2vec*abs(mu)**2)+a**3*self.c3sum/6
    Gx=Q*x+proj(X**3)/6
    mean=h/4*(np.vdot(Gx,Gx).real-EGsq)+np.mean(M**4+6*v*M*M+3*v*v-2*X*(M**3+3*v*M)+2*X**3*M-X**4)/24
    # E[Y² G(Y)] exact joint Wick expansion, P convolution products.
    Eyg2=M2*Qmu+2*M*82*v+M2*ENf+M*conv(M2,self.conv1)+conv(M,self.conv2)
    der=proj((2*(M**3+3*v*M)-3*X*M2+X**3)/12)-h/2*(Q*Gbar+proj(Eyg2)/2)
    b=np.sqrt(a)*(self.E.conj()@der).real
    # E[D G(Y)²] from mean and covariance of multiplication by Y²/2.
    Eyg=M*Qmu+82*v+M*ENf+conv(M2,self.conv1)/2
    C=(B.conj()@B.T).real
    for j,ef in enumerate(self.Ef):
      corr=M*conv(M*ef,self.conv1)+conv(ef,self.conv2)/2
      C[:,j]+=np.mean(self.Ef*corr,axis=(1,2,3))
    pot=M*(M-X)+v-h*Eyg
    H=-h/2*C
    for j,ef in enumerate(self.Ef):H[:,j]+=np.mean(self.Ef*(pot*ef),axis=(1,2,3))/2
    A=a*H/2
    assert np.max(abs(A-A.T))<2e-12
    return mean,b,(A+A.T)/2
def state(scale,phase):
 x=np.zeros(len(W),complex);x[ix[(0,0,0)]]=scale*.12
 for i,k in enumerate(W):
  if i<=61:continue
  x[i]=scale*(.03+.003*(i%5))*np.exp(1j*(phase+.47*i))/np.sqrt(Q[i]);x[ix[neg(k)]]=x[i].conj()
 return x
# Exact 2-real-mode Gaussian polynomial integration using 5x5 quadrature.
S=[(3,0,0),(-3,0,0)];sh=Shell(S);x=state(8.,.4);mu=state(8.,.6)
t,w=hermegauss(5);w=w/np.sqrt(2*np.pi)
m=0.;b=np.zeros(2);A=np.zeros((2,2))
for i,j in product(range(5),repeat=2):
 z=np.array([t[i],t[j]]);L=gate(x,mu+np.sqrt(a)*(z@sh.E));p=w[i]*w[j]
 m+=p*L;b+=p*L*z;A+=p*L*(np.outer(z,z)-np.eye(2))/2
M,B,H=sh.coeff(x,mu)
assert max(abs(m-M),np.max(abs(b-B)),np.max(abs(A-H)))<2e-12
print('two-mode exact Gaussian quadrature checks',abs(m-M),np.max(abs(b-B)),np.max(abs(A-H)))
S=[k for k in W if Q[ix[k]]==82];sh=Shell(S);assert len(S)==30
for amp in (2.,8.,16.):
 x=state(amp,.4);mu=state(amp,.5)
 # Deterministic translated gate pairs, not a physical trajectory.
 c=state(.4,.7);c1=state(.41,.8);u=state(.01,.2);u1=state(.012,.3)
 m0,b0,A0=sh.coeff(x,mu)
 mp,bp,Ap=sh.coeff(x+u+c,mu+u1+c1)
 mm,bm,Am=sh.coeff(x+u-c,mu+u1-c1)
 for name,M,B,H in [('odd',(mp-mm)/2,(bp-bm)/2,(Ap-Am)/2),('even',(mp+mm)/2-m0,(bp+bm)/2-b0,(Ap+Am)/2-A0)]:
    print('fixture',amp,name,'mean',M,'quadratic projected L2',np.sqrt(M*M+B@B+2*np.vdot(H,H).real))
