import numpy as np
def solve(t=.25,e=0, n=240):
 p=np.linspace(0,1,401)[1:,None];h=9*p**2;ww=(p**3-(p-1/400)**3)*4*np.pi/3
 X=np.linspace(.85, 6*(t+e),n)
 x=np.repeat(X,n);m=(4*(6*(t+e)-x))**.5*np.tile(np.linspace(-1,1,n),n);z=x+m*m;l=z/6-t
 g=j=0
 for _ in range(5):
  Y=(18*4.189-162*g+18*t*z-z*z+5.613*m*g)/.98785
  cap=(h+l+np.sqrt((h+l)**2+np.maximum(0,Y)/36+.0432*h*.57))/2
  j=np.sum(ww/cap,axis=0);g=np.sum(ww*p*p/cap,axis=0)
 low=5.6118*g-m*(z-18*t+2*j)
 rhs=np.sqrt(np.maximum(0,Y-4*m*m*j)*np.maximum(0,x-j))
 gap=np.where((j>x)|(Y<4*m*m*j),1e3,low-rhs)
 idx=np.argmin(gap)
 print(t,e,[round(float(b[idx]),5) for b in [gap,x,m,l,j,g,low,rhs]],flush=True)
for t in [.225,.25,.26,.265,.27,.28,.285,.29,.30]:
 solve(t,0,70)
