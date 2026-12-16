from value import *
from scipy.optimize import linprog
from pilot import energy
from math import *
x=np.arange(110.,200.1,.1)
t0=np.arange(110.,150.01,.5)
V=np.array([potential(t)[0] for t in t0])
def act(t):
 if t>=150:return (.06249*t**4+C(t,0))/1e6
 M=.0000305*t**3
 A=t*(.00025*t*t-1.954)
 r=max(0,(A-t**4/(12000*M))/M)
 return min((init(t)+t**4*r/24+C(t,r))/1e6,np.interp(t,t0,V)-.1)
A=np.array([act(t) for t in x])
A[0]=0
def solve(s,r):
 t=s
 J=energy(t,.10,0,.9858)/1e6
 z=np.arange(150,350,1.)
 m=np.arange(150,350,.25)
 costs=np.min((.06249*m**4+4*(z[:,None]-m)**2/.000224)/1e6,1)
 f=lambda u:2*np.arccosh(np.maximum(1,np.atleast_1d(u)[:,None]/r))
 E=f(x)-f(s)
 E2=2*(f(z)-f(s))
 box=np.vstack([np.column_stack([E,np.zeros(len(E))]),np.column_stack([E2,-np.ones(len(z))])])
 upper=np.r_[A-J-.14,costs-2*J]
 res=linprog(np.r_[np.zeros(len(r)),1],A_ub=box,b_ub=upper,bounds=(0,None),method='highs')
 if res.success:
  val=res.x[:-1];print(round(s,2),round(res.fun,2),[(round(float(a),1),round(float(b),3)) for a,b in zip(r,val) if b>1.e-4],flush=True)
for r in [np.arange(110,137.8,4),np.array([110,122,130,135]),np.array([110,124,133]),np.arange(110,137.7,2)]:
 for s in np.arange(136.4,139.6,.4):solve(s,r)
