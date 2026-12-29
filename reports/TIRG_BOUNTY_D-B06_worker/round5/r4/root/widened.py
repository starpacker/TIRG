import numpy as np
p=np.linspace(0,1,513)[1:,None];h=9*p**2;ww=(p**3-(p-1/512)**3)*4*np.pi/3
def solve(t,D):
 M=np.sqrt(24*(t+D))
 m=np.linspace(-M,M,501)
 x=6*(t+D)-m*m/4;z=x+m*m;l=D+m*m/8
 j=g=0
 for _ in range(5):
  u=np.minimum(np.maximum(j+m*m,9*t),z)
  Y=(18*4.189-162*g+18*t*u-u*u+5.613*m*g)/.98785
  cap=(h+l+np.sqrt((h+l)**2+np.maximum(0,Y)/36+.0144*h*.62))/2
  j=np.sum(ww/cap,axis=0);g=np.sum(ww*(p-1/512)**2/cap,axis=0)
 low=5.6118*g-np.where(m>0,m*(18*D+m*m/4),m*(m*m+3*j-18*t))
 k=np.maximum(np.where(m>0,2*m,-m),1e-9);Yp=np.maximum(Y-4*m*m*j,0);d=np.minimum(np.maximum(0,x-j),Yp/(4*k*k));rhs=np.sqrt(Yp*d)-k*d
 gap=np.where((j>x)|(Y<4*m*m*j),1e3,low-rhs)
 idx=np.argmin(gap)
 print(t,D,[round(float(b[idx]),5) for b in [gap,x,m,l,j,g,low,rhs]],flush=True)
for t in [.25,.27,.28,.29,.3,.305,.31,.315,.32]:
 for D in [0,.003,.01,.02]:
  solve(t,D)
