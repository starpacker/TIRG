"""Exploratory deterministic tail tests for the static leg integrals."""
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bridge'))
import numpy as np
from terms import aux,k,h,pair,two,space,spec,params,index,tri,norm
from local import wave
from scipy import fft
from scipy.special import ndtr,ndtri,betaincinv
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
def ip(x,y):return (x.conj()*y).real.sum(-1)
def grad1(a):
 out=np.zeros((len(a),123),complex)
 for i in range(3):
  for j,l in enumerate(index[:,i]):out[:,l]+=a[:,j,i].conj()/24
 return out
def ad(x,z):
 s=space(z)
 return z-spec(x*s)*.5
def mat():
 M=np.zeros((4096,3))
 H=np.zeros((123,3))
 for i,j in enumerate(sh):
  for a in j:
   for l in range(123):
    v=wave[a]-wave[l]
    M[(v%16)@np.array([256,16,1]),i]+=1/Q[l]
    if v@v<=9:
     H[np.where((wave==v).all(1))[0][0],i]+=(.02*(k[l]+9*(v@v)-k[a]))**2/Q[l]
 return M,H
M,H=mat()
T0=1/(24*np.sqrt(2))
C=(1/Q).sum()**.5
P=(1/Q**2).sum()**.5
def kernel(x,z,rad):
 # z ~ N(0,2h), a static independent Gaussian block
 y=(1-h*Q)*x+z
 X=space(x);Y=space(y);D=Y-X; XX=X*X;YY=Y*Y
 v=norm(x)/2-f2(XX)**2/24
 d0=x-spec(XX*X)/6
 F=.01*(2*spec(X*space(k*x))-k*spec(XX))
 d=d0+F
 gy=(k+1)*y+spec(Y*YY)/6
 G=space(gy)
 g=spec((.5*X+D/3)*D*D-h*G*YY/2)-h*(k+1)*gy
 r=h*d+.5*z
 hs=fft.fftn(1-.5*XX,axes=(1,2,3),norm='forward').reshape(len(x),-1)
 D1=np.sqrt(abs(hs)**2@M)+np.sqrt(abs(x)**2@H)
 T=rad[None,:]
 def f(q):return q[:,None]
 def e(q):return q[:,None,:]
 X2=f(f2(XX)); Y2=f(f2(YY)); D2=f(f2(D*D)); XD=f(f2(Y*D)); GY=f(f2(G*Y))
 Yi=f(np.abs(Y).max((1,2,3)))
 # trigonometric norm bound for passive and active displacement
 d2=T*T*(.5*.786*f((np.mean(XX**3,(1,2,3)))**(1/6))+.02*np.sqrt(41)) + T**3*.697/6
 dd=e(D1)*T[:,:,None]+d2[:,:,None]
 dx=T[:,:,None]/np.sqrt(q)
 dr=.5*np.sqrt(2*h)*T[:,:,None]+h*dd
 dh=T*(C*f(f2(1-XX/2))+.04*np.sqrt((k/Q).sum()/3)*f(np.sqrt((abs(x)**2@k)))) +d2
 Nh=f(n(d))+dh
 TT=1.004*T+h*np.sqrt(83)*Nh
 Ei=C*TT
 Di=np.sqrt(2*h*123+h*h*(k+2).sum())*T+h*np.sqrt(123)*Nh
 De=np.sqrt(2*h+h*h*83)*T+h*Nh
 # nonlinear parts of gradient
 GM=.5*1.348*TT*Y2 + .5*.786*f((np.mean(YY**3,(1,2,3)))**(1/6))*TT**2+.697*TT**3/6
 Gm=np.sqrt(83)*TT+.5*C*TT*Y2+.5*.786*f((np.mean(YY**3,(1,2,3)))**(1/6))*TT**2+.697*TT**3/6
 v1=.5*(1.348*T*D2+2*np.sqrt(42)*De*XD)
 v2=C*T*De*D2**.5*123**.25+.5*Di**2*f(n(2*y-x))+Di**2*De/3+.5*C*T*Di*De
 v3=h/2*(2*1.348*TT*GY+np.sqrt(42)*P*TT**2*f(n(gy))+(Yi+Ei)**2*Gm)
 Global=v1+v2+v3
 dg0=h*46*(np.sqrt(47)*TT+GM)+Global
 dd0=f(n(D1))*T+d2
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
 az=e(gather(azi))
 # adjoint of D'
 Z=space(azi)
 z2=azi-.5*spec(Z*XX)+.02*(spec(Z*space(k*x))+k*spec(Z*X)-spec(space(k*azi)*X))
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
 return np.exp(logw)*ans**2,1/B**2
def demo(chunk,rad):
 rng=np.random.default_rng(4641387)
 out=[]
 for i in range(chunk):
  x=aux(rng,64)/np.sqrt(Q)
  z=aux(rng,64)*np.sqrt(2*h)
  out.append(kernel(x,z,rad))
 return np.concatenate([np.stack(a,-1) for a in out],0)
def quote(Y,rad,N,lim):
 rank=np.array([1,4,9,21,65,129,257,513])
 val=Y[:,:,0]-Y[:,:,1]*lim
 quant=np.argsort(-val,axis=0)[rank-1,:]
 bound=np.maximum(0,np.take_along_axis(val,quant,axis=0))
 tail=betaincinv(rank,N+1-rank,1-np.exp(-14))
 mass=ndtr(ndtri(tail)[:,None]-rad)
 o=np.argsort(bound.ravel())
 v=bound.ravel()[o];p=np.minimum.accumulate(mass.ravel()[o])
 price=((p[:-1]-p[1:])*v[1:]).sum()
 print('cap',lim,'upper',price,'sample max',bound[0,:10].round(5))
if __name__=='__main__':
 import time
 r=np.arange(0,8.01,.125)
 start=time.time()
 y=demo(int(sys.argv[1]),r)
 print('seconds',time.time()-start,y.shape)
 for v in (.005,.01,.02,.03,.04,.08):quote(y,r,1000000,v)
