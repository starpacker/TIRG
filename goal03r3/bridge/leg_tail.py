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
 Ux,Uy,ell,gx,gy,F,g,XXf=moment(x,y,True)
 v=norm(x)/2-Ux
 d0=Q*x-gx
 d=d0+F
 r=h*d+.5*z
 hs=-.5*XXf;hs[:,W4[61]]+=1
 D1=np.sqrt(abs(hs)**2@M+np.maximum(0,abs(x)**2@S+2*(hs[:,W4].conj()*x).real@H))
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
 Nh=f(np.maximum(n(d),n(d0)))+dh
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

# Uniform over active and passive conditional integrals.
 nu=np.array([6.,12.,24.])
 sx=e(gather(x))+dx
 sd=e(np.maximum(gather(d),gather(d0)))+dd
 sj=e(gather(g))+dg
 sz=e(gather(z))+.045*T[:,:,None]
 s0=sd+sj
 aa=1-h*q
 beta=V-q.sum()+q+h*pair(q,q)
 # Changes in the passive log gate.
 XX2=f(f2(XX))
 GMX=.5*C*T*XX2+d2
 Bx=np.sqrt(83)*T+GMX
 By=np.sqrt(83)*TT+Gm
 A0=Q-1
 ax=np.sqrt(83)*T;ay=np.sqrt(83)*TT
 lin=2*f(n(A0*A0*(x-(1-h*Q)*y)/np.sqrt(Q)))*T+2*f(n(A0*A0*y))*(np.sqrt(.002)*T+h*Nh)
 mixX=2*ax*f(n(gx-A0*x))+GMX*(2*f(n(gx))+2*ax+GMX)
 mixY=2*ay*f(n(gy-A0*y))+Gm*(2*f(n(gy))+2*ay+Gm)
 cost=h/4*(lin+ay*ay+mixX+mixY)
 d4=123**.25*De
 X4=np.sqrt(XX2); Y4=np.sqrt(Y2); D4=np.sqrt(D2)
 asum=X+Y
 cubic=(f(f2(D**3))*(T+TT)/np.sqrt(2)+3*f(f2(D*D*asum))*De+
        3*f(f2(D*asum))*d4**2+(X4+Y4)*d4**3+
        np.sqrt(P)*(T+TT)*d4*(3*D4**2+3*D4*d4+d4**2))/24
 cost+=cubic
 loss=np.maximum(0,cost-f(ell))
 rej=np.minimum(1,loss/(1+.5*loss))[:,:,None]
 rej[:,-1]=1
 # At fixed Y the accepted branch includes a J derivative of coeff in [0,1].
 normD=(s0+abs(U-q)*sx+rej*U*sx)/np.sqrt(nu)
 cross=h*pair(sd,sd)+two(sj,h*sd+.5*sz)
 normG=((abs(beta)+rej*V)*pair(sx,sx)+two(s0,aa*sx)+cross)/np.sqrt(48.)
 # Bound the derivative in the first leg jointly over ordered r,j.
 Cs=np.array([c*a**(3-j)*b**r for j in range(4) for r in range(j)])
 Es=np.array([c*b**(3-j)*a**r for j in range(4) for r in range(j)])
 W0=abs(two(Cs,U)-Es*V).max(0)
 W1=abs(two(Cs,U-q)-Es*beta).max(0)
 W2=abs(np.roll(Cs,1,axis=-1)-Es*np.roll(aa,-1)).max(0)
 W3=abs(np.roll(Cs,-1,axis=-1)-Es*np.roll(aa,1)).max(0)
 A=((W0*rej+W1)*pair(sx,sx)+W2*pair(s0,sx)+W3*pair(sx,s0)+abs(Es).max(0)*cross)/np.sqrt(48.*nu)
 normA=np.sqrt((A*A).sum(-1))
 # Second envelope with exact accepted base at radius zero before shifts.
 xd=e(gather(x))
 sd0=e(np.maximum(gather(d),gather(d0)))
 sj0=e(gather(g))
 xx=x[:,index]
 z0=z[:,index];jj=g[:,index]
 def rms(y):return np.sqrt((abs(y)**2).mean(1))
 du=gu=au=0
 cc=abs(Cs-c).max(0);ee=abs(Es-c).max(0)
 for sign in (d,d0):
  tt=sign[:,index]
  for chi in (0,1):
   du0=(U-q)*xx+tt+chi*jj
   gu0=beta*pair(xx,xx)+two(aa*xx,tt+chi*jj)+h*pair(tt,tt)+chi*two(jj,h*tt+.5*z0)
   du=np.maximum(du,rms(du0));gu=np.maximum(gu,rms(gu0))
   pivot=n(grad1(two(c*du0,xx)-c*gu0))
   err=two(cc*rms(du0)*np.sqrt(nu),gather(x))/np.sqrt(48.)
   err+=ee*rms(gu0)
   au=np.maximum(au,pivot+np.sqrt((err**2/nu).sum(-1)))
 varD=dd+dg
 varX=pair(sx,sx)-pair(xd,xd)
 varCross=cross-(h*pair(sd0,sd0)+two(sj0,h*sd0+.5*e(gather(z))))
 var0=sd0+sj0
 normD=np.minimum(normD,e(du)+(varD+abs(U-q)*dx+rej*U*sx)/np.sqrt(nu))
 normG=np.minimum(normG,e(gu)+(abs(beta)*varX+rej*V*pair(sx,sx)+two(varD,aa*sx)+two(var0,aa*dx)+varCross)/np.sqrt(48.))
 dA=(W0*rej*pair(sx,sx)+W1*varX+W2*(pair(varD,sx)+pair(var0,dx))+W3*(pair(sx,varD)+pair(dx,var0))+abs(Es).max(0)*varCross)/np.sqrt(48.*nu)
 normA=np.minimum(normA,f(au)+np.sqrt((dA*dA).sum(-1)))
 vals=np.stack((normD.max(-1),normG.max(-1),normA),axis=1)
 weight=np.exp(logw)
 weight[:,-1]=np.exp(1.5)
 strength=vals*weight[:,None,:]**.25
 return np.stack((strength*B[:,None,:],strength),axis=1)*(1+1e-7)+1e-9
if __name__=='__main__':
 tmp,fn=force.prepare()
 r=np.random.default_rng(44011785)
 rad=np.array([0,.125,.25,.5,1,2,4,8])
 top=np.vstack([kernel(aux(r,128)/np.sqrt(Q),aux(r,128)*np.sqrt(2*h),rad,fn) for _ in range(24)])
 print('max',top.max(0).round(3))
 print('p95',np.quantile(top,.95,axis=0).round(3))
