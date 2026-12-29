import numpy as np
p0=np.linspace(0,1,380)[1:];h=9*p0**2;ww=(p0**3-(p0-1/380)**3)*4*np.pi/3
def solve(t,D):
 def vals(y,report=False):
  x,m,s=y
  k=18*(D+t)-3*x;z=m*m+s+x;p=m*m+s;l=D+m*m/8+s/9
  if k-.75*m*m-s<0:return 10+(.75*m*m+s-k)
  s=k-.75*m*m;p=m*m+s;z=min(9*t,x+p);l=D+m*m/8+s/9
  j=g=0
  for i in range(6):
   Y=(18*4.189-162*g+18*t*z-z*z+5.61185*m*g)/.98785
   if Y<0:return 10-Y
   cap=(h+l+np.sqrt((h+l)**2+Y/36+.0144*h*.64))/2
   j=np.sum(ww/cap);g=np.sum(ww*(p0-1/380)**2/cap)
  B=18*4.189-162*g+18*t*z-z*z+3*5.61185*m*g+.016*Y+36*t*p-2*p*p-9*m*m*j
  d=x-j
  if d<0:return 10-d
  if B<0:return 10-B
  r=2*(s/3)**1.5
  low=5.6118*g-(m*(18*D+.25*m*m+.5*s-3*d) if m>0 else m*(m*m+3*j-18*t))-r
  gap=low-np.sqrt(B*d)
  if report:print(t,D,[round(float(b),5) for b in [gap,x,m,s,k,j,g,l,d,B,low]],flush=True)
  return gap
 from scipy.optimize import differential_evolution
 a=differential_evolution(vals,[(.8,6*(t+D)),(-2.3,2.3),(0,2.6)],tol=.003,seed=15,popsize=6,maxiter=30)
 vals(a.x,True)
for t in [.26,.27,.28,.29,.30]:
 solve(t,0)
