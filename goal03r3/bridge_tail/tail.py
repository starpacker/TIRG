"""Deterministic upper envelopes for the static leg integrals."""
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bridge'))
import numpy as np
from terms import aux,k,h,pair,two,params,index,tri,norm
from local import wave
import force
from scipy import fft
Q=k+2
q=tri+2
a,b,c,U,V=params()
j=np.arange(4)[:,None]
s=c*a**(3-j)*b**j
t=c*b**(3-j)*a**j
u=s+t-t.sum(1,keepdims=True)
L=s@U-t@V
rho=L-u@q-h*t@pair(q,q)
alpha=u+h*two(t,q)
sh=[np.flatnonzero(k==i) for i in tri]
def gather(x):
 return np.stack([np.sqrt(norm(x[:,l])) for l in sh],axis=1)
def n(x):return np.sqrt(norm(x))
def f2(x):return np.sqrt((x*x).mean((1,2,3)))
def grad1(a):
 out=np.zeros((len(a),123),complex)
 for i in range(3):
  for j,l in enumerate(index[:,i]):out[:,l]+=a[:,j,i].conj()/24
 return out
def setup():
 I=np.flatnonzero(force.vis)
 lookup=force.tables[2][I,:]
 j=force.idx[lookup]
 D=np.where((j*j).sum(-1)<=9,np.searchsorted(force.a,force.code(j)),123)
 A=.02*(k[None,:]+9*(j*j).sum(-1)-k[I,None])
 A[D==123]=0
 WI=1/Q[None,:]
 M=np.bincount(lookup.ravel(),weights=np.broadcast_to(WI,D.shape).ravel(),minlength=len(force.idx))
 S=np.bincount(D.ravel(),weights=(WI*A*A).ravel(),minlength=124)[:123]
 H=np.bincount(D.ravel(),weights=(WI*A).ravel(),minlength=124)[:123]
 return M,S,H,I,lookup,D,A
M,S,H,I,lookup,Dm,Cm=setup()
W4=np.searchsorted(force.ids,force.a)
Bgrid=14
def grid(x):
 c=np.zeros((len(x),Bgrid,Bgrid,Bgrid//2+1),complex)
 l=wave[:,2]>=0
 c[(slice(None),*wave[l].T)]=x[:,l]
 return fft.irfftn(c,axes=(1,2,3),norm='forward')
def adj(p,hs,x):
 # short shell sum, global scalar result derivative in all modes
 v=np.zeros_like(p)
 for i,w,m,c in zip(I,lookup,Dm,Cm):
  v+=p[:,i,None]*(hs[:,w]+c*x[:,m]).conj()
 return v
T0=1/(24*np.sqrt(2))
C=(1/Q).sum()**.5
P=(1/Q**2).sum()**.5
def kernel(x,z,rad,moment):
 # z ~ N(0,2h), a static independent Gaussian block
 y=(1-h*Q)*x+z
 Ux,Uy,_,gx,gy,F,g,XXf=moment(x,y,True)
 v=norm(x)/2-Ux
 d0=Q*x-gx
 d=d0+F
 r=h*d+.5*z
 hs=-.5*XXf;hs[:,W4[61]]+=1
 D1=np.sqrt(abs(hs)**2@M+abs(x)**2@S+2*(hs[:,W4].conj()*x).real@H)
 X=grid(x);Y=grid(y);D=Y-X; XX=X*X;YY=Y*Y; G=grid(gy)
 T=rad[None,:]
 def f(q):return q[:,None]
 def e(q):return q[:,None,:]
 Y2=f(f2(YY)); D2=f(f2(D*D)); XD=f(f2(Y*D)); GY=f(f2(G*Y))
 Yi=f(np.abs(Y).max((1,2,3)))
 # trigonometric norm bound for passive and active displacement
 d2=T*T*(.5*.786*f((np.mean(XX*XX*XX,(1,2,3)))**(1/6))+.02*np.sqrt(41)) + T**3*.697/6
 dd0=f(D1)*T+d2
 dd=dd0[:,:,None]
 dx=T[:,:,None]/np.sqrt(q)
 dr=.5*np.sqrt(2*h)*T[:,:,None]+h*dd
 dh=T*(C*f(f2(1-XX/2))+.04*np.sqrt((k/Q).sum()/3)*f(np.sqrt((abs(x)**2@k)))) +d2
 Nh=f(n(d))+dh
 TT=1.004*T+h*np.sqrt(83)*Nh
 Ei=C*TT
 Di=np.sqrt(2*h*123+h*h*(k+2).sum())*T+h*np.sqrt(123)*Nh
 De=np.sqrt(2*h+h*h*83)*T+h*Nh
 # nonlinear parts of gradient
 GM=.5*1.348*TT*Y2 + .5*.786*f((np.mean(YY*YY*YY,(1,2,3)))**(1/6))*TT**2+.697*TT**3/6
 Gm=.5*C*TT*Y2+.5*.786*f((np.mean(YY*YY*YY,(1,2,3)))**(1/6))*TT**2+.697*TT**3/6
 v1=.5*(1.348*T*D2+2*np.sqrt(42)*De*XD)
 v2=C*T*De*D2**.5*123**.25+.5*np.sqrt(42)*Di*De*f(n(2*y-x))+Di**2*De/3+.5*C*T*Di*De
 v3=h/2*(2*1.348*TT*GY+np.sqrt(42)*P*TT**2*f(n(gy))+np.minimum((Yi+Ei)**2,np.sqrt(42)*(np.sqrt(Y2)+np.sqrt(P)*TT)**2)*Gm+38.45*(np.sqrt(Y2)+np.sqrt(P)*TT)**2*TT)
 Global=v1+v2+v3
 dg0=h*46*(np.sqrt(47)*TT+GM)+Global
 
 dg=np.broadcast_to(dg0[:,:,None],dd.shape)
 logw=np.minimum(1.5,f(v)+T*f(n(d0/np.sqrt(Q)))+T*T/4)
 prop=.0005*((f(n(d0))+dh)**2+(f(n(F))+.04*T*np.sqrt((k/Q).sum()/3)*f(np.sqrt(abs(x)**2@k))+.02*np.sqrt(41)*T*T)**2)
 Root=np.sqrt(prop/2)
 B=(1+Root+prop/2)*np.exp(Root/(1+Root))
 # triads
 xh=x[:,index]
 dh0=d[:,index]; gh0=g[:,index]; rh0=r[:,index]
 TXX=pair(xh,xh)
 a0=alpha.mean(0); a1=abs(alpha-a0).max(0); ra=rho.mean();rd=abs(rho-ra).max()
 tx=abs(t).max(0)
 T1=(xh*TXX).real.mean(1)[:,0]
 mu=.0026
 def paircost(a,b,c,da,db,dc):
  return T0*(da*pair(b,c)+(a+da)*pair(db,c)+(a+da)*pair(b+db,dc))
 A=e(gather(x)); D=e(gather(d)); G=e(gather(g)); R=e(gather(r))
 sign=lambda u: np.maximum(abs(u),abs(u-mu))
 ans=f(sign(T1[:,None]*L).max(1))+abs(L).max()*paircost(A,A,A,dx,dx,dx)[:,:,0]
 azi=grad1(a0*TXX)
 # adjoint of D'
 z2=adj(azi,hs,np.column_stack((x,np.zeros(len(x)))))
 for l in (0,1):
  m=dh0+l*gh0
  R0=pair(dh0,dh0)*h+l*two(gh0,rh0)
  value=T1[:,None]*rho+(TXX*m).real.mean(1)@alpha.T-(xh*R0).real.mean(1)@t.T
  xder=grad1(ra*TXX+two(xh,a0*m))+z2
  linear=f(n(xder/np.sqrt(Q)))*T+f(n(azi))*d2
  if l: linear+=f(n(azi))*dg0
  W=D+l*G; dw=dd+l*dg
  dw0=dd0+l*dg0
  rem=abs(ra)*T0*(.578*T**2*np.sqrt((A*A/pair(q,q)).sum(-1))+.193*T**3/np.sqrt(q.prod()))
  rem+=T0*(.578*T**2*np.sqrt((a0*a0*W*W/pair(q,q)).sum(-1))+dw0*(
      T*np.sqrt((a0*a0*two(A*A,1/q)).sum(-1))+.578*T**2*np.max(abs(a0)/np.sqrt(pair(q,q)))))
  rem+=rd*paircost(A,A,A,dx,dx,dx)[:,:,0]+(a1*paircost(W,A,A,dw,dx,dx)).sum(-1)
  rem+=h*(tx*paircost(A,D,D,dx,dd,dd)).sum(-1)
  if l:rem+=(tx*(paircost(A,G,R,dx,dg,dr)+paircost(A,R,G,dx,dr,dg))).sum(-1)
  ans=np.maximum(ans,f(sign(value).max(1))+linear+rem)
 # Last endpoint is a separate homogeneous bound for all radii >=8.
 weight=np.exp(logw)
 assert rad[-1]==8
 weight[:,-1]=np.exp(1.5)
 inv=1/B
 inv[:,-1]=0
 # Numerical guards conditional on double arithmetic as documented.
 ans=ans*(1+1e-7)+1e-9
 weight*=1+1e-7
 inv=np.maximum(0,inv*(1-1e-7)-1e-9)
 return np.maximum(0,np.stack((weight*ans**2-.005*inv**2,weight*ans-.15*inv),axis=1))
